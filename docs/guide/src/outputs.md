# Output reference

These are the files a run writes to its output folder: the time series of what was
measured, checkpoints, fields for pictures, and a record of exactly what ran. This
chapter says what they hold, so you can turn the numbers into results.

**The format of the HDF5 files.** Every HDF5 file the program writes has the integer attribute `output_format` at its
root, now 1. It grows when a program that reads the present files would misunderstand the new ones; new attributes, series
and columns do not change it, so read what you need by name. `roemer` and the Python package refuse a file whose number is
higher than the one they know. A file without this attribute is read as `output_format` 1. The names of an
observer's columns hold no comma and no slash, and no two are the same: a run with others stops before its first step.

## What exactly ran

The HDF5 file records it in its attributes: `run_file` is the run file as read, `version` the program's version and `git_commit` the commit it was
built from (`-modified` if a source file that goes into the program had uncommitted changes). A program built
from a copy without git (a rented machine) does not know its commit, also when the copy lies inside another git repository: build it with `ROEMER_GIT_COMMIT=<commit>`
set, else `git_commit` is "unknown" and `roemer run` warns when the run starts.

Every file is written atomically: it is complete or absent, never half-written, so a run that's interrupted
never leaves you a truncated file.

## `checkpoints/<name>.ckpt` after the end

A run that completes removes its checkpoints. With `[checkpoint] keep_last = true` in the run file it keeps one,
`checkpoints/<name>.ckpt`, of its last step (at `t_end`, or the whole step nearest to it), and its log names it; `roemer run --from` that file with a
later `t_end` continues the run ([Checkpoints](checkpoints.md#continuing-a-completed-run)).

## The rest-mass budget: the `fluid_interventions` series

A star run on refined levels with a `fluid` observer writes, at each of that observer's
outputs, one row of the series `fluid_interventions` in its HDF5 file: what changed the rest mass in the interval
since the row before (the first row: zeros). The terms are explained under [Interventions](neutron-star-matter.md#interventions).

| Column | Meaning |
|---|---|
| `t` | Time |
| `rest_mass` | The rest mass Σ D h³ over the composite grid (the `fluid` observer's `rest_mass`) |
| `change` | Its change since the row before |
| `outflow` | Rest mass that left through the faces of level 1's active region (negative: entered) |
| `regrid` | Rest mass added when boxes moved, merged or were rebuilt |
| `<path>_cells` | Cells where the path acted, for each path: `covered`, `strong_field`, `excised`, `tau_nonpositive`, `reset_below`, `cold`, `cold_collapsed`, `momentum_cap`, `floor` |
| `<path>_mass` | Rest mass the path added (negative: removed); zero for `covered`, `cold`, `cold_collapsed` and `momentum_cap` |
| `zero_fluxes` | Face fluxes set to zero (not finite), counted at every Runge–Kutta stage |
| `remainder` | `change` − (−`outflow` + Σ `<path>_mass` + `regrid`): round-off, unless something is not accounted for |

At the end the attribute `fluid_interventions` sums up the whole run (cells and rest mass per path, the outflow, the
regrids, the zeroed fluxes and where the first one was), and the log has the same line. Checkpoints keep
the counters (section `fluid.budget`), so a resumed run writes the rows of one run straight through.

## Where the floor of χ acts: the `chi_floor` attribute

The evolution uses χ = 10⁻⁶ wherever χ is smaller. This is meant for the few points next to a black hole's puncture, where χ = ψ⁻⁴
goes to 0. In a [cosmological run](cosmology.md) the floor is 10⁻⁶/a_ref² and follows the expansion.
The observers divide by the same χ, except for the constraints of a periodic box, which take χ as it is.
When a point is below the floor the log says so once, and the output has the attribute `chi_floor`: the floor, when it was first seen to act, at how many of
the grid points at most (all boxes, their ghost points included) and when, and the smallest χ and when. A run without the
attribute never met the floor when it was looked at: at the start, at the end and whenever an observer is due.

A few points at a puncture are normal. Many points, or any in a spacetime without a black hole, mean that the run no longer solves the
equations from the first time given. `roemer testbed` writes the
same line to its provenance file.

## Horizons to be careful with: the attributes `<series>_too_coarse`, `<series>_large_expansion` and `<series>_shrinks`

A `horizon` observer writes every surface it finds. Three attributes, each named after the observer's series, count the rows that need care, and the log says each
once when it first happens:

- **`horizon_too_coarse`:** the mean radius has fewer than 5 cells of the level the surface was read from. The mass can then be wrong by some per cent.
- **`horizon_large_expansion`:** the expansion, which vanishes on a horizon, is still large on the surface: its largest value (the column `residual`) times 2 M_irr is
  above 0.1. Do not rely on that row's mass and spin.
- **`horizon_shrinks`:** the irreducible mass is below 0.99 of the largest that this observer wrote before. In general relativity a black hole's area does not fall, so the run no longer
  describes this hole: use a finer grid, and Z4c if you chose another formulation. Rows that one of the other two attributes counts are left out of the comparison. After two holes have merged, the old
  horizon of each may shrink inside the common one. In scalar–Gauss–Bonnet gravity an area may fall, and the rule is not applied.

Each holds the rule, the number of rows, the first and the last time, and the worst value with its time. To find the rows themselves, apply the rule to the columns
`mean_radius`, `residual` and `M_irr`. An output without these attributes has no such row. [Apparent horizons](black-holes.md#apparent-horizons) says what the
limits rest on.

## <a id="waves-short-waves"></a>The spheres of Ψ₄ and `adm`: the attributes `<series>_rings` and `<series>_short_waves`

The observers `waves` and `psi4` read Ψ₄ on spheres of n rings (`n_theta`) with 2n points each. A sphere with too few points cannot tell a short wave in the
fields from a mode of low order: n rings take a part of order l′ for a mode of order l when l + l′ is above 2n − 1. The default is 48 rings. On fields with waves
of 5 to 8 cells' length the modes were then wrong by less than 0.1 % of those waves; with 12 rings by up to 14 %, with 24 by up to 8 %. `roemer check` and the
start of a run warn of an `n_theta` below 48.

The [worldtube record](null-infinity.md) `cce_worldtube` is read in the same way, its metric in place of Ψ₄; 17 rings, enough for its 16 orders, were wrong by up to 12 % of the short waves there, 48 by less than 0.1 %.

- **`waves_rings`, `psi4_rings`, `cce_worldtube_rings`, `adm_rings`:** the number of rings. A run begun with fewer rings by an earlier default keeps them when it resumes, and the log says so.
- **`waves_short_waves`, `psi4_short_waves`:** on one of the observer's spheres the orders above `l_max` (above 4 for `psi4`) have more than half of the largest Ψ₄ (rms) seen there so far. The attribute holds the rule, the number
  of rows, the first and the last time, and the largest part with its time; the log says it once. With 48 rings the modes are still read right, but look at the
  grid: such waves often come from a level too coarse for them, or `l_max` is too small. The energy of `psi4` is that of all orders and counts them. An output without the attribute has no such row.

The integrals of `adm` are taken on such a sphere too, 48 rings by default. The angular momentum J_z is as sensitive to short waves as the modes: with 16 rings its error on such fields was 30 to 1000 times that with 48.
The mass M_ADM hardly notices them; on a sphere close to a star's surface or a hole it changed by up to 0.09 % from 16 to 48 rings.

## <a id="no-horizon"></a>Outputs without a horizon

A row of `horizon` without numbers (NaN) means that none was found. That is normal before a horizon forms. Two attributes count the other cases:

- **`horizon_left_box`**: the start of the search or the surface did not fit the box. A horizon may be there. The log names the level on which it is found, if there is one.
- **`horizon_not_found`**: there was no horizon for another reason, although one had been found before or the initial data has one.

The names begin with the observer's series. The log says each once, with the reason.

## The time step of a universe: the `background_error` attribute

Only in a cosmological run whose time steps do not follow the expansion: when a homogeneous universe stepped as the run passes a
relative error of 10⁻³ in the scale factor or the Hubble rate, the largest error, and the errors at the end
([cosmology](cosmology.md)).

## 3D output and visualisations: the `fields` observer

Numbers tell you what happened; pictures let you see it. A `fields` observer in a
[run file](run-files.md) writes chosen fields on the grid, every refinement box, at regular
times, in a form ParaView and VisIt open directly (XDMF + HDF5). Here is one with every key:

```toml
[[observe]]
kind = "fields"
every = 5.0
fields = ["alpha", "chi", "K", "H"]   # the default (a star run adds "rho")
levels = "all"                         # or a list, e.g. [1, 4] (1 = the coarsest)
stride = 1                             # every stride-th point along each axis (2: one eighth of the data)
precision = "double"                   # or "single": half the disk space
plane = "xy"                           # optional: only the plane z = [grid] centre ("xz", "yz" likewise)
plane_at = 0.0                         # optional, with plane: where the plane lies on its axis
```

**Fields.** You can choose from:

- `alpha` (the lapse), `chi` (the conformal factor χ), `psi` (ψ = χ^(−1/4), for punctures about 1 + m/2r);
- `K` (the trace of the extrinsic curvature, K̂ + 2Θ), `Khat`, `Theta`, `beta` (the shift, a vector), `Gamma`
  (Γ̃^i, a vector), `gt_xx` … `gt_zz` (the conformal metric), `At_xx` … `At_zz` (the trace-free conformal
  curvature);
- `H` (the Hamiltonian constraint) and `M` (|M| = (γ^ij M_i M_j)^½, the momentum constraint);
- `psi4_re`, `psi4_im` and `abs_psi4`: the Weyl scalar Ψ₄, computed at each point exactly as the `waves`
  observer computes it (the same Weyl parts and the same tetrad, with angular vectors orthonormal in the grid's metric, centred on `[grid] centre`), so at a grid
  point the field is computationally equivalent (identical to the last bit) to what the wave extraction finds there. It is radiation only in the wave zone; near the black holes it is
  just a curvature component. On a sphere it differs from its [value at infinity](known-limitations.md#psi4-finite-radius);
- in star runs, `rho`, `press` (the pressure) and `vel` (v^i, a vector);
- with the M1 neutrino transport, `nu_E` (the radiation's energy density E of ν_e, ν̄_e, ν_x, code units, three
  components) and `nu_flux_factor` (|F|/E of each: 0 for trapped radiation at rest, 1 for free streaming).
- in magnetised runs (`[fluid.magnetic]`), `B` (B^i, a vector, code units of 8.35 × 10¹⁹ G), `b2`
  (b² = b^μ b_μ of the comoving field, twice the magnetic pressure) and `divB` (the discrete ∇·B̃ of the cells, to
  check that it stays at round-off), each the mean of the eight cells about a point.
- in boson-star and Proca-star runs, `phi_re`, `phi_im` and `abs_phi`: the complex field φ of a boson star,
  or the scalar potential Φ of a Proca star (NaN on boxes that carry no matter).

Scalar–Gauss–Bonnet runs (`system = "scalar_gauss_bonnet"`) have a `fields` observer of their own, with the same keys and files:
`phi` (the scalar) and `alpha` (the lapse of g_ab), NaN at excised points.

`H` and `M` are NaN within four points of a box's faces, and the Ψ₄ fields within five, where their stencils
would leave the box. The derived fields are computed on the processor when they are written; on the GPU the
state is copied back for every observer step anyway, so they work the same there.

**A plane instead of the volume.** With `plane`, only one layer of points is written from each box the plane
cuts: the layer nearest the plane, whose true coordinate is recorded. That makes the files small enough to
write often, which is what a visualisation needs: for the R1 binary, the orbital plane of every box of all seven
levels is about 0.6 MB per output in single precision, against gigabytes for the volume.

**Levels.** Every box of every chosen level is written as a block of its own, and nothing is resampled, so
what you see is exactly what the simulation held. The levels overlap: the coarse ones reach far out, where the
waves travel, and the fine ones hold the black holes. To make one picture, paint the levels from coarsest to
finest, so each point shows the finest level that has it; `benchmarks/tools/render_fields.py` does exactly
that (and in ParaView you can show one level at a time, or put the finer blocks on top).

**Files.** For a run `<name>` and an observer without a name of its own, whose series is `fields`:

```text
<name>_fields.xmf            the XDMF file: every output so far, a temporal collection
<name>_fields/000000.h5      one HDF5 file per output time (000001.h5, …)
    /level<L>_box<B>/<field>   [nz][ny][nx] (vectors [nz][ny][nx][3]), float64 or float32; on a plane one of
                               the three sizes is 1
```

Each block is a uniform grid (XDMF `3DCoRectMesh`, geometry `ORIGIN_DXDYDZ` in the global coordinates), so
nested levels and boxes that move or merge (`[grid.follow]`, `[grid.chains]`) appear exactly as they were. The run's main
file `<name>.h5` records the outputs too: series `fields` (t, blocks) and `fields_blocks` (output, level, box,
origin x0/y0/z0, spacing dx, points nx/ny/nz).

**Several `fields` observers.** A second observer of the same kind needs a `name`, and its files and series carry it. With `name = "whole"` they are
`<name>_whole.xmf`, `<name>_whole/000000.h5`, …, and the series `whole` and `whole_blocks`.

**Opening the files.**
- *ParaView:* File → Open → `<name>_fields.xmf`, choose "XDMF Reader" (or "Xdmf3 Reader S"), Apply. The times
  appear in the animation toolbar and each box is a block (Multiblock Inspector, or "Extract Block" for one
  level). A slice or contour of `alpha` or `chi` shows the black holes; `H` on a log scale shows where the
  constraints are violated.
- *VisIt:* Open → `<name>_fields.xmf`; the blocks appear as domains of one mesh, the times as a time series.
- *Python:* the HDF5 files open with h5py (`h5py.File("<name>_fields/000000.h5")["level1_box1/alpha"][...]`,
  indexed `[iz, iy, ix]`); the XDMF file is plain XML.

**A visualisation.** For plane output, the script `benchmarks/tools/render_fields.py` makes a looping visualisation and a still:

```text
python3 benchmarks/tools/render_fields.py results/binary_r1_movie_fields.xmf --movie r1.mp4 --still r1.png --at 150
```

By default it shows two panels: χ near the black holes, and r Re Ψ₄ over the whole plane (multiplied by the
radius so the waves keep their brightness as they spread out), with the time in M. It writes MP4 when ffmpeg is
installed, and otherwise an animated GIF or WebP. `--help` lists the choices (other fields, sizes, colour scale).
It needs numpy, h5py and matplotlib. The run file `verification/orbiting-binary/runs/binary_r1_movie.toml` is the R1
binary with such an observer.

**Disk space.** `roemer check` tells you the size of one output and of all of them (for the boxes as laid out
at the start; with `[grid.chains]`, boxes that merge later make it smaller). Per box it is (points per side /
stride)³ values per field, or (points per side / stride)² on a plane, at 8 bytes each (4 in single
precision). For example, 5 levels of 129³ with the four default fields are 340 MB per output. If that's too
much, thin with `plane`, `stride`, `levels`, fewer `fields` or `precision = "single"`.

**Stopping and resuming.** The XDMF file is written again (atomically) at every output from the series in
`<name>.h5`, which the checkpoints hold, and every HDF5 file is written once, atomically. So a resumed run
carries on with the same collection, and a run stopped and resumed writes the same files, byte for byte, as one
that ran straight through. A run started afresh in the same folder overwrites the files it writes again; files
of a longer earlier run beyond the new last output stay on disk but aren't listed in the XDMF file.

## Tracer histories: the `tracers` observer

A `tracers` observer in a star run ([Neutron stars](neutron-star-collapse.md#tracer-particles) explains what tracers are and
how they move) writes into the run's own `<name>.h5`, like the other observers: one series for the whole group
and one per tracer, each a row per output.

```toml
[[observe]]
kind = "tracers"
every = 1.0              # output interval
count = 1000             # placed by rest mass (or points + box_min + box_max, or positions)
rho_min = 1e-8           # optional: only matter denser than this (default 100 × rho_atm)
integrate_every_steps = 1  # steps of level 1 per tracer step
unbound = "bernoulli"    # or "geodesic"
```

For an observer without a `name` of its own (with one, that name stands in place of `tracers` at the start of each series):

| Series | Columns |
|---|---|
| `tracers` | t; how many tracers are `moving`, have `left` the grid, are `excised`; how many moving ones are `unbound`; `unbound_mass`, that count times the rest mass each tracer stands for (when placed by mass; NaN otherwise) |
| `tracers_0001`, `tracers_0002`, … | t; position x, y, z; `rho` (rest-mass density) and `eps` (specific internal energy, the temperature proxy) of the matter there; `vx`, `vy`, `vz` (the Eulerian velocity v^i); `minus_u_t` (−u_t) and `bernoulli` (−h u_t); `unbound` (1 or 0, by the observer's criterion); `status` (0 moving, 1 left the grid, 2 entered the excised region) |

Each tracer's quantities are interpolated to its position (trilinearly, on the finest box there). A tracer that
has stopped repeats its last state, so all series have the same rows. The root attribute `tracers_tracers` says
how they were placed (and, by mass, the rest mass of each), how often they step and which criterion counts as
unbound.

In Python:

```python
import h5py
f = h5py.File("star.h5")
t, x, unbound = (f["tracers_0007"][c][...] for c in ("t", "x", "unbound"))
```

The tracers' state travels in the checkpoints, so a resumed run writes histories computationally equivalent to one
that ran straight through, and a GPU run the same as the processor's.

## When a run fails: what the output says

A run that ends with an error after its first step has begun, whatever the error is, still writes its output: every
row observed until then, and the attribute `result` = "failed at t = …: the error". Its last checkpoint stays, so
the run can go on from there when the cause is gone; `result` is then that of the whole run.

## The failure snapshot

*For stars on refined grids, on the processor and the GPU.*

When a refined star run stops, on a failed primitive recovery or because a value is no longer finite, it writes
what it was doing before it exits:

- `failure_<name>_t<time>.h5` and `failure_<name>_t<time>.xmf` in the output folder. The groups
  `failed_level<L>_box<B>` (the box the message names, or else the first box with a non-finite value, as it was when
  the run stopped) and `parent_level<L-1>_box<B'>` hold every Z4c field at the points (`chi`, `gt_xx` … `gt_zz`,
  `Khat`, `At_xx` … `At_zz`, `Theta`, `Gamma_x` …, `alpha`, `beta_x` …) and the fluid's `D`, `S_x` … `tau` and
  `rho`, `vel_x` …, `press` at the cells, ghost cells included. Each group's attributes give its level, box, time,
  first point (`origin_xyz`), first cell centre (`cell_origin_xyz`) and spacing; datasets are (z, y, x), z slowest.
  The XDMF file opens it in ParaView or VisIt (a grid of points and one of cells per group).
- Once a horizon exists, the finest boxes' states after each of their last four fine steps are kept, in memory on
  the processor and as copies on the card (downloaded only when the run fails). They are written as
  `ring1_level<L>_box<B>` (the most recent) to `ring4_…`, spacetime and conserved variables. Observers fire only at
  coarse steps, which on a deep grid are many fine steps apart; the ring shows how the NaN develops.
- One log line per box: largest |Γ̃|, |K|, |Θ| and |Ã_ij|, smallest α and χ, the algebraic constraints' largest
  violations |det γ̃ − 1| and |γ̃^ij Ã_ij|, and how many points and cells are not finite.

The output's attribute `failure_snapshot` names the file. There are no keys: the snapshot costs nothing until a
horizon exists, and then a copy of the finest boxes per fine step.
