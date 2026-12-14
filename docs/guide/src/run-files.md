# Run-file reference

This is the chapter you'll keep coming back to. A run file is a short TOML file that tells `nr-run` what to
set up, how to evolve it and what to measure. This chapter lists the keys it can contain, with their defaults.

> **Two formats.** Format 2 describes any evolution the software can do (grids and refinement
> levels, black holes, neutron stars, observers, one HDF5 output file); see [Format 2](#format-2)
> below. If you're starting something new, that's the one you want. Format 1, described first, is the
> spacetime-pumping study's format: `nr-run` reads it when built with the `pump` feature
> (`cargo install nr-run --features pump`). Format 1 is **frozen**: it keeps working for reproducing the
> study, but gets no new features; new runs use format 2. See [Format versions](#format-versions).

A format 1 run file is TOML with `format = 1` and five sections. Units: G = c = 1, so lengths and
times are in the same unit L (for example, L = 1 m). The defaults are the baseline protocol of
the study, so a file only needs to say what differs from it.

## `[pump]`: the light pulses

The pump fires light pulses from emitters on a ring in the plane z = 0, one after another,
so the firing pattern rotates. These keys shape the pulses and the pattern.

| Key | Default | Meaning |
|---|---|---|
| `amplitude` | required | Field amplitude A of each pulse; the strength ε = U/R grows as A² |
| `emitters` | 4 | Number of emitters N on the ring |
| `ring_radius` | 3.0 | Ring radius R |
| `impact_parameter` | 1.0 | Distance b by which each pulse misses the axis (sets its angular momentum) |
| `cycles` | 1 | Number of turns K (N·K pulses) |
| `interval` | 0.75 | Time between consecutive pulses; one turn takes N·interval |
| `wavelength` | 1.5 | Wavelength of the light |
| `width` | 0.8 | Gaussian width σ of each pulse |
| `polarisation` | `"linear"` | `"linear"`, `"circular+"`, `"circular-"`, `"spin-aligned"`, `"spin-anti"` (the last two need a tilt) |
| `tilt_degrees` | 0.0 | Out-of-plane angle; even emitters fire up, odd ones down |
| `focus` | `"start"` | Where each pulse has its waist: `"start"` (its position at t = 0) or `"emitter"` (so every turn reaches the centre alike) |

## `[grid]`

| Key | Default | Meaning |
|---|---|---|
| `h` | wavelength/10 | Target grid spacing; the actual spacing makes the point count odd |
| `half` | 11.0 | Half-width of the cubic box |
| `t_end` | 24.0 | End time |
| `eps_ko` | 0.05 | Kreiss–Oliger dissipation strength |
| `radpower` | 4.0 | Fall-off power of the NewRad boundary correction; `"none"` for plain Sommerfeld |
| `sample_every` | 4 | Full-state measurements every k steps (and on the last) |

The time step is dt = h/4.

## `[gauge]`

| Key | Default | Meaning |
|---|---|---|
| `lapse` | `"1+log"` | `"1+log"`, `"harmonic"` or `"frozen"` |
| `shift` | `"gamma-driver"` | `"gamma-driver"` or `"frozen"` |
| `kappa1`, `kappa2` | 0.02, 0.0 | Z4c constraint damping |
| `eta` | 2.0 | Gamma-driver damping |

## `[observe]`

| Key | Default | Meaning |
|---|---|---|
| `radii` | [8.0, 9.0] | Gravitational-wave extraction spheres |
| `n_theta` | 12 | Gauss–Legendre nodes in θ on each sphere (2·n_theta in φ) |
| `cap_cos` | 0.5 | Polar caps: \|cos θ\| > cap_cos (the pulses never cross them) |
| `adm_radius` | 9.5 | Sphere for the ADM integrals and the volume measures |
| `inner_radii` | [1.0, 2.0] | Small spheres for angular momentum and storage |
| `komar` | false | Also record the Komar angular momentum and the Killing-defect storage |

All radii must lie at least 1 inside the box.

## `[run]`

| Key | Default | Meaning |
|---|---|---|
| `codes` | `["nonlinear"]` | `"nonlinear"` and/or `"linear"` |
| `gpu` | false | Evolve on the GPU |
| `integrator` | `"rk4"` | `"rk4"` or `"lsrk"` (low-storage, GPU only) |
| `out_of_core` | off | `"auto"` or a number of x-planes per slab (GPU + lsrk) |
| `checkpoint_minutes` | 15.0 | Interval between checkpoints |

## Older run files

If you have files in the older `key = value` form (format 0), they're read as before, with the same keys
unsectioned (`evolve_lapse`, `harmonic` and `evolve_shift` instead of `lapse`/`shift`).
You can convert them with:

```sh
nr-run convert old.run      # writes old.toml
```

The conversion is lossless: both files give the same configuration.

## Format 2

Format 2 is the general format, and the one to use for anything new. Here's a complete example, a single
black hole on three nested levels with a horizon finder, with the main options noted in comments:

```toml
format = 2

[grid]
spacing = 0.5            # coarsest spacing
points = 49              # per side; n ≡ 1 (mod 4) when levels > 1
levels = 3               # nested boxes, spacing halved each
centre = [0.0, 0.0, 0.0] # all levels are centred here
boundary = "radiative"   # or "periodic" (one level only)
follow = 1               # optional: refined boxes follow puncture 1, or "mean" (the punctures' mean)
follow_from = 1          # refined levels from this one on move (1 = every refined level; the coarsest never moves)
# or, for several black holes: one chain of boxes per puncture (instead of follow)
# chains_from = 2        # levels from this one on hold one box per puncture, each following it
# chain_points = 33      # points per side of those boxes (default: points)

[initial_data]
kind = "punctures"       # "flat", "punctures" or "tov" (a neutron star, below)
solver = "finite-difference"       # Bowen–York only: or "spectral" (one or two punctures, solved to round-off)
# n_a = 40                         # spectral only: collocation points in A, B and φ (defaults 40, 40, 16; at most 64)
# n_b = 40
# n_phi = 16
[[initial_data.puncture]]
mass = 0.5
position = [0.0625, 0.0625, 1.0]   # not on a grid point of any level
momentum = [0.0, 0.0, 0.0]         # non-zero momentum or spin: Bowen–York data
spin = [0.0, 0.0, 0.0]

[gauge]
lapse = "1+log"          # "1+log", "harmonic", "frozen"
shift = "gamma-driver"   # "gamma-driver", "gamma-driver-b", "harmonic", "frozen"
lapse_k = "k-hat"        # or "full": the slicing with K = K̂ + 2Θ instead of K̂
eta = 2.0
kappa1 = 0.02
initial_lapse = "pre-collapsed"    # or "one"

[evolution]
t_end = 40.0
courant = 0.25           # dt = courant × spacing (coarsest level)
dissipation = 0.1
device = "cpu"           # or "gpu": the same results bit for bit, through nr-run

[[observe]]
kind = "horizon"
every = 1.0
puncture = 1             # search around puncture 1 (tracked); or omit for the grid centre
r0 = 0.55                # start radius / 1.3
```

Observers are how you say what to measure. Each `[[observe]]` block picks a `kind` and how often to record
it (`every`); the table lists each kind's own keys with their defaults, and the columns it writes.

| Observer | Keys (defaults) | Columns |
|---|---|---|
| `constraints` | `level` (finest), `r_in` (0), `r_out` (0.8 × the level's half-width) | t, H_rms, M_rms |
| `adm` | `radius` (0.8 × the coarsest half-width), `n_theta` (16) | t, M_ADM, J_z |
| `horizon` | `puncture` or the centre, `level` (finest), `r0` (1.0), `l_max` (6); for a common horizon also `max_separation` (3 total masses), `retry_shrink` (off) | t, M_irr, mean_radius, residual, J_x, J_y, J_z (quasi-local angular momentum with the coordinate rotation vectors), M_H (Christodoulou mass), chi (dimensionless spin), J_akv (angular momentum with the approximate Killing vector, valid also for distorted horizons and coordinates), lambda_akv (the AKV's eigenvalue times R²: 0 for an exact Killing vector, 4 for the first non-Killing mode of a round sphere), M_2, M_3, M_4, J_2, J_3, J_4 (the horizon's mass and spin multipoles, Ashtekar et al. 2004; for Kerr these are the horizon's, not the field multipoles M(ia)ⁿ); in a star run instead t, M_irr, mean_radius, residual, rest_mass_outside |
| `track` | — | t, x, y, z of each puncture (moved along −β) |
| `psi4` | `radius` (0.8 × the coarsest half-width), `n_theta` (12) | t, \|ψ₄₂₀\|, \|ψ₄₂₂\|, E_rad |
| `waves` | `radii` ([0.8 × the coarsest half-width]), `l_max` (4), `n_theta` (2 l_max + 4) | t, then `r<R>_l<l>m<m>_re` / `_im` for every radius and mode: the Ψ₄ modes, each sphere on the finest level that holds it |
| `fluid` | — (star runs) | t, rho_c, rho_max, rest_mass, alpha_c |
| `fields` | `fields` (["alpha", "chi", "K", "H"], star runs also "rho"; also Ψ₄ as `psi4_re`, `psi4_im`), `levels` ("all", or a list such as [1, 3]), `stride` (1: every point), `precision` ("double" or "single"), `plane` (none: the volume; "xy", "xz" or "yz"), `plane_at` (the grid centre) | 3D data for ParaView and VisIt, or a plane for films: `<name>_fields.xmf` (XDMF) and one HDF5 file per output in `<name>_fields/`, every refinement box a block of its own; in `<name>.h5` the series t, blocks and `fields_blocks`. Fields, files, how to open them and how to make a film: [Output reference](outputs.md#3d-output-and-films-the-fields-observer); `nr-run check` reports the disk space |

**A neutron star** (`kind = "tov"`, one level) is a polytropic TOV star p = K ρ^Γ, evolved as a Γ-law perfect
fluid; [Neutron stars](fluids.md) covers it in depth. These are its keys:

```toml
[initial_data]
kind = "tov"
k = 100.0
gamma = 2.0
rho_c = 1.28e-3
rho_atm = 1e-10          # the atmosphere's density
pressure_factor = 1.0    # the initial pressure times this (e.g. 0.995: a perturbation that starts a collapse)
velocity = 0.0           # a radial velocity a·r/R inside the star (R its isotropic radius); a < 0 inward

[evolution]
cowling = false          # true: the spacetime stays fixed, only the fluid evolves
fluid_excision_lapse = 0.2   # inside a black hole formed by collapse: the fluid is held at the atmosphere
                             # where the lapse is below this, inside the apparent horizon; 0 turns it off
```

**When a star collapses.** Once a `horizon` observer has found an apparent horizon, the fluid inside it is held at
the atmosphere wherever the lapse is below `fluid_excision_lapse` (default 0.2), and wherever its primitive
variables can't be recovered. Without this, the fluid near
the centre of the young black hole sooner or later produces a state faster than light and the run stops a few M
after the horizon forms. Nothing outside the horizon is touched, and a run in which no horizon appears is the same
bit for bit as before. The log says when it first acts ("fluid held at the atmosphere where α < 0.2 inside the
apparent horizon (r < …; …), from t = …"), and the output keeps that line as the attribute `fluid_excision`. Without
a `horizon` observer it never acts. [Neutron stars](fluids.md) explains the choice.

**Other `[gauge]` keys:** `kappa2` (0) for constraint damping, and `scheme` = `"z4c"` (default), `"ccz4"` or
`"z4cc"`, as in the [benchmarks](benchmarks.md).

**The gauge of a published binary.** `shift = "gamma-driver-b"` evolves the Gamma driver in its B form, with an
extra field Bⁱ (∂₀βⁱ = ¾Bⁱ, ∂₀Bⁱ = ∂₀Γ̃ⁱ − ηBⁱ, where ∂₀ = ∂ₜ − βʲ∂ⱼ), and `lapse_k = "full"` slices with the
full trace K = K̂ + 2Θ instead of K̂, as BSSN does. Together they're the gauge of Brügmann et al. (2008). The B
form is for vacuum runs only. [Black holes](black-holes.md) explains when it actually changes the result.

The notes below explain the behaviours that don't fit in a table.

**The common horizon.** In a run with two or more punctures, a `horizon` observer without `puncture` searches
for the **common horizon**: from the last surface found (also across a resume) or from ellipsoids along the
punctures' axis. Times before it forms give NaN, and a surface whose expansion is far from zero anywhere is
rejected, not reported. The search starts once the punctures are within `max_separation` (default 3 total
masses) of each other. A search that finds nothing is expensive, so if you give `retry_shrink` (e.g. 0.9), a
failed search is tried again only once the separation has fallen below that fraction of what it was; it's off
by default, so every output searches and the first common horizon is found as early as possible. Once found,
it is searched at every output.

**Moving boxes.** With `follow`, the refined boxes move in whole cells of their parent to stay centred on the
puncture (as tracked by `track`). If a moved box would leave its parent, `nr-run check` and the run stop with
an error, not a crash.

**Chains of boxes.** For several black holes, `chains_from = k` gives each puncture its own boxes: the levels
from k on (k = 1 is the first refined level) hold one box per puncture, centred on it and following it, while
the coarser levels stay single boxes centred on `centre`. As the black holes approach, two boxes of a level
that would overlap are merged into one box covering both (the log says when), and their finer boxes merge in
turn once they meet. A `horizon` observer with `puncture` searches in that puncture's box; without `puncture`,
the common horizon is searched in a box holding every puncture, i.e. once the boxes have merged.

**GPU.** `device = "gpu"` runs flat, puncture and TOV runs (refined or not) on the graphics card, CUDA or HIP.
Every observer, checkpoint and resume gives the processor's results to the last bit. A study's own kinds run
on the processor.

**Waveforms.** Once a run has recorded a `waves` series, you can analyse it with
`nr-run waves FILE.h5 --mass M [--series waves] [--order 2] [--omega0 W] [--out FILE.csv]`. It gives you
the radiated energy and angular momentum at each radius, the modes extrapolated to infinity in retarded
time (a fit in 1/R of the given order across the radii; use radii spread over a factor of two or more), and with
`--out` a CSV of R ψ_lm and the strain R h_lm at infinity. The cut-off ω₀ of the fixed-frequency integration should
be below the signal's lowest frequency (default: a quarter of the (2,2) mode's mean frequency; for a head-on
collision, where only m = 0 radiates, give it).

**Counting levels.** `levels` and `observe.level` count from 1 (the coarsest). `nr-run check` refuses a file
whose horizon search cannot fit its level, or a puncture on a grid point.

**Output:** one HDF5 file, `<name>.h5`:
- root attributes: format, version, git commit, the run file, the result;
- one group per observer, with one dataset per column.

A `fields` observer also writes 3D files beside it (an XDMF file and one HDF5 file per output time).

It is rewritten every five minutes and at the end.

**Checkpoints:** a checkpoint is written every 15 minutes to `checkpoints/<name>.ckpt` in the output
folder, with the previous one kept. Running the same command again resumes from it, and the result
equals an uninterrupted run bit for bit. A checkpoint written by a different run file is refused.

## Format versions

The run-file format will change as the software grows, and you'll want your old files to keep working when it
does. Every run file states its format (`format = 2`), and a reader refuses formats it does not know. The
policy for changes:

- **Old files keep working.** When a new format N appears, each release ships an upgrade step from N − 1 to N.
  An older file is upgraded in memory when it is read, step by step, so a file written for any earlier format
  still runs; only the newest format has a runner.
- **`nr-run convert`** writes the upgraded file next to the old one, so it can be edited in the new format
  (today it converts the older `key = value` files to format 1, with `--features pump`).
- **The repository moves first.** A release that introduces format N converts the repository's own run files,
  and a test checks that every run file in the repository parses with the current reader.
- **Results are not rewritten.** The copy of a run file stored with its results records what actually ran and
  stays in the format it was run with.
- **Format 1 is frozen.** The spacetime-pumping study's format is kept as it is, read by the study's crate
  (`nr-run --features pump`), for reproducing the published results. Whether to move the study to format 2 is
  decided after its production runs end.

