# Output reference

These are the files a run writes to its output folder: the time series of what was
measured, the summaries of radiated energy and angular momentum, and a record of exactly what ran. This
chapter says what each file and column means, so you can turn the numbers into results.

## The time series: `<name>.csv` and `lin_<name>.csv`

There's one row per sample (every `sample_every` steps). The linear partner's file has the same
columns; for it, the geometry is the Z4c image of the linearised metric.

| Column | Meaning |
|---|---|
| `t` | Time |
| `adm_mass`, `adm_jz` | ADM mass and angular momentum about z, on the ADM sphere |
| `theta_rms` | RMS of the Z4c constraint variable Θ inside the ADM sphere |
| `alpha_min` | Smallest lapse on the grid (1 = flat; small values mean strong gravity) |
| `em_energy` | Electromagnetic energy inside the ADM sphere, (1/8π)∫(E² + B²) |
| `jz_r<r>` | Angular momentum about z on the inner sphere r (ADM form, flat measure) |
| `P_R<R>`, `T_R<R>` | Radiated power dE/dt and torque dJ_z/dt on extraction sphere R |
| `Pcap_R<R>`, `Tcap_R<R>` | The same over the polar caps only |
| `lz_r<r>` | The light's own angular momentum inside r (inner spheres, then the ADM sphere) |
| `S_r<r>` | Difference of the two, S = J_z − L_z |
| `jk_r<r>` | (`komar = true`) Komar angular momentum, with the curved normal and area |
| `SK_r<r>` | (`komar`) The same difference with the Komar integral, J_K − L_z |
| `SV_r<r>` | (`komar`) Killing-defect term of the Komar integral: a volume integral, zero in axisymmetry |

The last three are linked by the identity J_K = L_z + S_V + (constraint residual), so S_K − S_V is
the constraint residual plus quadrature effects.

## `summary.csv`

This is the short version of a run: one line per run and extraction radius.

```
name, n, h, amplitude, M_ctt, radius, E_rad, J_rad, E_caps, J_caps, seconds
```

- `M_ctt`: the ADM mass of the initial data.
- `E_rad`, `J_rad`: radiated energy and angular momentum (time-domain integration of Ψ₄).
- `E_caps`, `J_caps`: the same over the polar caps only.
- `seconds`: wall time.

## `ffi_summary.csv`

This file gives the radiated energy and angular momentum from fixed-frequency integration of the stored Ψ₄
series, which is more robust against slow drifts than the time-domain sums. It has one line per run,
cut-off frequency ω₀ and radius:

```
name, omega0, radius, E_ffi, J_ffi, E_caps_ffi, J_caps_ffi
```

## `<name>.run` and `<name>.provenance.txt`

These two files let you tell, long afterwards, exactly what produced a result.

- `<name>.run` is the run file as read, with every value explicit.
- `<name>.provenance.txt` records the program version, the git commit it was built from
  (`-modified` if the source had uncommitted changes) and the run file.

Every file is written atomically: it is complete or absent, never half-written, so a run that's interrupted
never leaves you a truncated file.

## 3D output for ParaView and VisIt (format 2: the `fields` observer)

A `fields` observer in a [format-2 run file](run-files.md#format-2) writes the fields on the whole grid, every
refinement box, at regular times:

```toml
[[observe]]
kind = "fields"
every = 5.0
fields = ["alpha", "chi", "K", "H"]   # the default (a star run adds "rho")
levels = "all"                         # or a list, e.g. [1, 4] (1 = the coarsest)
stride = 1                             # every stride-th point along each axis (2: one eighth of the data)
precision = "double"                   # or "single": half the disk space
```

**Fields.** `alpha` (lapse), `chi` (conformal factor χ), `psi` (ψ = χ^(−1/4), for punctures ≈ 1 + m/2r), `K`
(trace of the extrinsic curvature, K̂ + 2Θ), `Khat`, `Theta`, `beta` (shift, a vector), `Gamma` (Γ̃^i, a vector),
`gt_xx` … `gt_zz` (conformal metric), `At_xx` … `At_zz` (trace-free conformal curvature), `H` (Hamiltonian
constraint), `M` (|M| = (γ^ij M_i M_j)^½, the momentum constraint), `abs_psi4` (|Ψ₄|, with the tetrad of the
`psi4` observer centred on `[grid] centre`; meaningful in the wave zone), and in star runs `rho`, `press`
(pressure) and `vel` (v^i, a vector). `H` and `M` are NaN within four points of a box's faces and `abs_psi4`
within five, where their stencils would leave the box. The derived fields cost one constraint evaluation
(H, M) or one Weyl evaluation (|Ψ₄|) per box and output, on the processor; on the GPU the state is copied back
for every observer step anyway.

**Files.** For a run `<name>` and the observer's series `fields` (or `fields_<k>` when a file has several):

```text
<name>_fields.xmf            the XDMF file: every output so far, a temporal collection
<name>_fields/000000.h5      one HDF5 file per output time (000001.h5, …)
    /level<L>_box<B>/<field>   [nz][ny][nx] (vectors [nz][ny][nx][3]), float64 or float32
```

Each refinement box is a block of its own: a uniform grid (XDMF `3DCoRectMesh`, geometry `ORIGIN_DXDYDZ` in the
global coordinates), so nested levels and boxes that move or merge (`follow`, `chains_from`) are shown exactly
as they were; each output time is a spatial collection of its blocks. Coarser levels overlap finer ones; to see
only the finest data, show the blocks of one level, or use a threshold on the block name. The run's main file
`<name>.h5` records the outputs too: series `fields` (t, blocks) and `fields_blocks` (output, level, box, origin
x0/y0/z0, spacing dx, points nx/ny/nz).

**Opening the files.**
- *ParaView:* File → Open → `<name>_fields.xmf`, choose the reader "XDMF Reader" (or "Xdmf3 Reader S"), Apply.
  The time steps appear in the animation toolbar; each box is a block (Multiblock Inspector, or the filter
  "Extract Block" for one level). A slice or contour of `alpha` or `chi` shows the black holes; `H` on a log
  scale shows where the constraints are violated.
- *VisIt:* Open → `<name>_fields.xmf` (the Xdmf reader is chosen by the extension); the blocks appear as domains
  of one mesh, the times as a time series.
- *Python:* the HDF5 files open with h5py (`h5py.File("<name>_fields/000000.h5")["level1_box1/alpha"][...]`,
  indexed `[iz, iy, ix]`); the XDMF file is plain XML.

**Disk space.** `nr-run check` reports, per `fields` observer, the size of one output and of all of them (for
the boxes as laid out at the start: with `chains_from`, boxes that merge later make it smaller). Per box it is
(points per side / stride)³ × values per point × 8 bytes (4 for single); for example 5 levels of 129³ with the
four default fields are 340 MB per output. Thin with `stride`, `levels`, fewer `fields` or `precision =
"single"`.

**Resume.** The XDMF file is written again (atomically) at every output from the series in `<name>.h5`, which the
checkpoints hold; every HDF5 file is written once, atomically. A resumed run continues the same collection, and a
run stopped and resumed writes the same files, byte for byte, as one that ran straight through. A run started
afresh in the same folder overwrites the files it writes again; files of a longer earlier run beyond the new last
output stay on disk but are not listed in the XDMF file.
