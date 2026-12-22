# FUKA at resolution 11: where the memory goes, and how to fit it in one machine

Written 17 Dec 2026 from FUKA's source (bitbucket.org/fukaws/fuka at 34513e8, the Kadath library inside it) and
ScaLAPACK's redistribution code (`REDIST/SRC/pdgemr.c`, `pgemraux.c`), against the three failed resolution-11
runs of our Γ = 2 test binary. Nothing here has been run yet; the predictions to check first are listed at the end.

**Result.** The stock solver needs **5 copies of the dense Jacobian at once**, 5 × 67.5 GB = **338 GB at
resolution 11, whatever the number of ranks**. No configuration key changes that (resolution must be odd, the
domains are already the minimum), and Kadath's memory pool keeps the matrices of each finished stage allocated
on top. A patch to one function (`src_par/do_newton.cpp`,
[`fuka/do_newton_lowmem.patch`](fuka/do_newton_lowmem.patch)) brings it to **1 copy (~70–80 GB, fits iconia)**
or **2 copies (~140–150 GB, fits a 192–200 GB machine)**, with the same Jacobian and the same LU factorisation
with partial pivoting, so the same solution to round-off.

## 1. The size of the system

FUKA's BNS solver uses Newton–Raphson on the whole spectral system: every Newton step builds the full Jacobian,
column by column, as a dense matrix and solves it with ScaLAPACK's `pdgesv` (`System_of_eqs::do_newton`,
`src_par/do_newton.cpp`). Nothing is sparse and there's no iterative solver in Kadath.

**Domains** (`Space_bin_ns`, `src/Space/Bin_ns/space_bin_ns.cpp`, the constructor used by
`include/Solvers/bns_xcts/bns_xcts_setup.cpp`): for each star a nucleus, an outer-adapted shell (inner edge to the
surface) and an inner-adapted shell (surface to `rout`), plus `nshells` extra shells chosen automatically
(`set_arb_boundsv3`; 0 in our runs, the `.0.0.` in the file name); 5 bispheric domains around both stars;
`outer_shells` shells (0); the compactified domain. With 0 shells: 2 × 3 + 5 + 1 = **12 domains**.

**Resolution keys.** `binary.res` is the only resolution of the binary: every domain gets it
(`Space_bin_ns(…, bconfig(BIN_PARAMS::BIN_RES))`; spherical domains (res, res, res − 1) points in (r, θ, φ),
bispheric ones (res, res, res)). `ns1.res` and `ns2.res` are only the resolution of each star's *isolated*
TOV/rotating solution, which is interpolated onto the binary grid as the first guess (BNS README: "the highest
resolution the *isolated* dataset will be ran at"). So **stars at 11 with the binary at 9 is not a configuration
FUKA has**: it would need per-domain resolutions in `Space_bin_ns`, its regrid and its matching to the bispheric
domains (code, not config). The binary resolution must be odd: `bns_xcts_regrid.hpp` exits with "New Resolution
is invalid. Must be odd (9,11,13,etc)", so **res 10 is not possible**. The automatic increase goes
`initial_resolution` → +2 → … → `binary.res` (`bns_xcts_driver.cpp`), here 9 → 11 in one step, and only the
TOTAL stage runs at 9.

**Unknowns.** Kadath counts, per field and domain, the spectral coefficients minus those removed by regularity
and the Nyquist mode (`nbr_unknowns_val_domain` of each domain type). The fields are P (conformal factor), N
(lapse), β^x, β^y, β^z, H (log-enthalpy) and φ (velocity potential), **all seven in all 12 domains**: outside
the stars H and φ are kept as unknowns and set to zero by the equations `H = 0`, `phi = 0`
(`bns_xcts_stages.cpp`). Add the two stellar surfaces (`nbr_unknowns_from_adapted`) and 6 numbers in the TOTAL
stage (xaxis, ome, Hc1, Hc2, omes1, omes2). Per field (symmetric in z) and domain at res 11: nucleus 936, shell
1078, bispheric 1221. Totals (`tools/fuka_dof.py`, which implements those rules):

| res | stars (2 × 3 domains) | bispheric (5) | compactified | surfaces + numbers | **N** | 8N² |
|---|---|---|---|---|---|---|
| 9 | 2 × 11,068 | 22,230 | 3,897 | 126 + 6 | **48,395** | 18.7 GB |
| 11 | 2 × 21,323 | 41,580 | 7,436 | 196 + 6 | **91,864** | 67.5 GB |
| 13 | 2 × 36,594 | 69,810 | 12,675 | 282 + 6 | **155,961** | 194.6 GB |

Res 11 gives exactly the solver's own line "DOF / rank = 91864 x 91864 / 16", so the counting is right.
N grows like res³ (×1.90 from 9 to 11, ×1.70 from 11 to 13) and the matrix like res⁶ (×3.6, ×2.9).
`outer_shells 1` would add 7,436 unknowns (N = 99,300, 78.9 GB per copy); one `nshells` per star adds 14,872
(N = 106,736, 91.1 GB). About 20 % of N (18,678 at res 11) is H and φ outside the stars, identically zero.

## 2. Where the memory goes: 5 copies of the matrix

`do_newton` (stock), per Newton step, with M₁ = 8N² bytes = 67.5 GB at res 11 summed over all ranks:

1. **`col_J`**: each rank computes its columns of J (`do_col_J`, a full column of N numbers each) on a
   1 × nproc process grid with block size 256 and keeps them in a `std::vector<Array<double>>`: **1 M₁**.
   `Array` has a copy constructor and no move constructor, so each time the vector grows it copies all columns
   held so far (a transient of up to 2× the part already built).
2. **`J_in`**: the same columns copied into one block-cyclic array: **1 M₁**. `col_J` is never released: it lives
   until the end of the function.
3. **`J`**: the matrix on a 2D process grid (`split_2d`: 8 ranks → 2 × 4) for `pdgesv`: **1 M₁**.
4. **`pdgemr2d`** (ScaLAPACK's redistribution, J_in → J): `pdgemr.c` allocates "the worst case, when the buffer
   sizes == the memory block sizes": a send buffer of the rank's whole local part of the source and a receive
   buffer of its whole local part of the destination (`setmemory(&ptrsendbuff, memoryblocksize(ma))`, same for
   `mb`; `memoryblocksize` = local rows × local columns): **2 M₁**. When `malloc` fails it prints
   **"xxmr2d:out of memory"** and exits (`mr2d_malloc`, `pgemraux.c`).

Peak in `pdgemr2d`: **5 M₁ = 337.6 GB at res 11** (93.7 GB at res 9, 973 GB at res 13), plus a small part per
rank (the spectral space and the equations). The rank count only changes how it is split, not the total.

5. **Kadath's memory pool keeps it.** Every `Array` takes its memory from `MemoryMapper` (`include/memory.hpp`):
   "By redirecting these calls and keeping the allocated memory by circumventing deallocations, significant
   runtime can be saved". Released blocks go to a free list for blocks of *exactly the same size* and are never
   returned to the system. `col_J`, `J_in` and `J` are `Array`s, so after a Newton step their 3 M₁ stay allocated;
   the next step of the same system reuses them, but **a system of another size (the next stage or the next
   resolution) allocates new ones while the old ones stay resident**. At res 11 the TOTAL stage has N = 91,864;
   TOTAL_BC and ECC_RED replace the unknown H by two scale factors (N ≈ 78,500, 49 GB per copy). So a stock run
   that reached TOTAL_BC would hold 3 × 67.5 = 203 GB from TOTAL plus 5 × 49 = 247 GB for the new system. The
   same effect likely explains the unexplained abort of 15 Dec ("aborted by a signal at the start of the
   full-binary stage … memory was ample"): at res 9 the fixed-Ω stage (N ≈ 41,300, 3 × 13.7 = 41 GB kept) followed
   by TOTAL (5 × 18.7 = 94 GB) is ~135 GB, more than iconia has; after the restart TOTAL ran in a fresh process.

(GB = 10⁹ bytes here; `free -g` and the cgroup cap count GiB = 1.074 GB.) This explains all three failures:

| run | stage reached | predicted memory | machine |
|---|---|---|---|
| 16 ranks, 122 GB | building J_in | col_J + J_in = 2 M₁ = 135 GB (8.4 GB/rank, more during the vector's growth) | killed by the kernel |
| 6 ranks, 105 GB cap | building J_in | 2 M₁ / 6 = 22.5 GB = **21.0 GiB per rank** (measured: "21 GB per rank"), 135 GB in all | cgroup kill at 105 GB |
| 16 and 8 ranks, 256 GB | `pdgemr2d` | col_J + J_in + J = 202.5 GB, + send and receive buffers 2 × 67.5 = 337.6 GB > 256 (GB or GiB) | "xxmr2d: out of memory", at both rank counts |

So the linear model M(NP) = A + B·NP in the README and in `04_solve_bns.sh` is wrong: the peak doesn't fall with
fewer ranks, and **no number of ranks fits res 11 below ~340 GB with the stock code.** The res-9 TOTAL stage fitted
because 5 × 18.7 = 93.7 GB < 122 GB (but see item 5).

## 3. What doesn't help (checked)

| lever | effect |
|---|---|
| fewer or more MPI ranks | none on the total (see above); only the per-rank share |
| `binary.res 10` | refused: resolution must be odd |
| stars at 11, binary at 9 | not a FUKA configuration: `ns*.res` only sets the isolated solutions; per-domain resolution is a code change in the space, the regrid and the matching |
| `nshells`, `outer_shells` | add domains: more unknowns (above) |
| `solver_precision`, `solver_max_iterations` | change the number of Newton steps, not the matrix |
| Gauss–Newton (`SOLVER::GAUSS_NEWTON` in Kadath) | also forms JᵀJ: one more copy |
| `do_newton_with_linesearch` (Kadath's other parallel path) | same pattern: `matloc_in` + `matloc` + 2 buffers = 4 M₁; not used by the BNS solver |
| OpenMP | Kadath has none; threads only inside the BLAS (useful for the factorisation, not for memory) |
| an iterative solver, or Newton with a frozen / lower-resolution Jacobian | not in FUKA or Kadath; new code (and the spectral Jacobian is badly conditioned for unpreconditioned Krylov methods) |
| removing H and φ outside the stars | N 91,864 → 73,186 (42.8 GB per copy) but Kadath's system has no per-domain unknowns; a larger change in the solver, not pursued |

## 4. The patch: `fuka/do_newton_lowmem.patch`

One function, `System_of_eqs::do_newton` in `src_par/do_newton.cpp`. It checks (`git apply --check`) against
34513e8 and passes a syntax check; it has not been built or run yet.

1. **No `col_J`, and the matrices outside the pool.** Each column from `do_col_J` is written straight into
   `J_in` (one column at a time in a temporary). `J_in` and `J` are plain `std::vector<double>` (same
   column-major layout as the `Array`s: `Array::set(j, i)` is `data[j·nrow + i]`), so their memory goes back to
   the system when they are released (glibc maps blocks this large separately and unmaps them on free), and
   later stages and resolutions don't pile up. Saves 1 M₁, the vector's growth copies and the pooled matrices
   of earlier systems. Always on.
2. **`KADATH_LINSOLVE=1d`**: `pdgesv` runs on the 1 × nproc grid the matrix was built on: no 2D matrix, no
   redistribution. The right-hand side is all on process row 0 (every rank has all N rows), its single column on
   process (0,0); the solution and `info` are broadcast from there with `MPI_Bcast`. **Peak ≈ 1 M₁** + the
   panel buffer of the factorisation (N × 256 × 8 B = 0.19 GB per rank) + the per-rank part. Only for
   Newton–Raphson (the BNS default).
3. **Otherwise (2D, the default)**: the 2D grid as before, but `pdgemr2d` moves `J_in` in chunks of
   256 × nproc columns, so its two buffers are 2 × N × 256 × nproc × 8 B in all (3.0 GB at 8 ranks) instead of
   2 M₁. `J_in` is freed after the last chunk, as before. **Peak ≈ 2 M₁ + 3 GB** + the per-rank part.
4. `ipiv` gets N + 256 entries (`pdgesv` needs local rows + block size; the stock N was short for 1 rank).

**Rank count limit.** ScaLAPACK (reference build, 32-bit integers) indexes each rank's local matrix with 32-bit
offsets, so the local part must stay below 2³¹ = 2.15 × 10⁹ numbers. In 1d mode the local part is N × N/NP:
NP ≥ 4 at res 11 (8.44 × 10⁹ / 2.15 × 10⁹ = 3.9) and NP ≥ 12 at res 13 (2.43 × 10¹⁰ / 2.15 × 10⁹ = 11.3).
Use NP = 16 in both.

Same Jacobian, same right-hand side, same `pdgesv` (LU with partial pivoting) in both modes; only the
distribution of the matrix over the ranks differs, so Newton steps agree to round-off (~10⁻¹² relative) and the
converged data are the same within `solver_precision` (10⁻⁸). The solver prints `Linear solve: 1d grid, …` or
`2d grid, …` in `solve.log` so the mode can be checked afterwards.

**Speed.** The LU is (2/3)N³ = 5.2 × 10¹⁴ flops at res 11 (8.6 × 10¹³ at res 9) per Newton step in both modes.
On a 1 × nproc grid each 256-wide panel is factored by one rank while the others wait (≈ N² × 256 = 2.2 × 10¹²
flops serialised per step, minutes), and the trailing updates are spread evenly; on 2D grids the panel work is
shared. Expect 1d to be somewhat slower per factorisation (estimate: 1.2–2×); the Jacobian assembly
(`do_col_J`, ~N/nproc columns per rank, MPI only) is the same in both. The stock log's "Load and redistrib
Jacobian" and "Inverting the matrix" lines at res 9 give both times for scaling to res 11: the LU ×6.8 ((91,864/48,395)³), the assembly ×3.6 if one column costs ∝ N.

## 5. Recommended configurations

`bns_0000.settings` needs **no change** for 1 and 2: resolution 9 → 11 stays as it is. The changes are the
patch (build) and an environment variable (run).

**Build** (once per machine): in `03_build_grhayl_fuka.sh`, before `cd "$HOME_KADATH"` / the library's
`cmake` (line 51), add

```sh
git -C "$HOME_KADATH" apply --check "$RECIPE_DIR/fuka/do_newton_lowmem.patch" 2>/dev/null \
  && git -C "$HOME_KADATH" apply "$RECIPE_DIR/fuka/do_newton_lowmem.patch"
```

(the first line makes it a no-op once applied), then rebuild the library and `codes/FUKA/BNS`.

### 1 (recommended). Resolution 11, `KADATH_LINSOLVE=1d`, on iconia

```sh
KADATH_LINSOLVE=1d MPIRUN_ARGS="-x KADATH_LINSOLVE" NP=16 ./04_solve_bns.sh prod
```

- Memory: 67.5 GB (the matrix) + 16 × (0.19 GB panel + the per-rank part, ≲ 1 GB by the 6-rank fit) ≈
  **70–90 GB**, under the 105 GB cap we used on iconia's 122 GB, with 15–35 GB to spare. NP = 16 (one rank per
  physical core) for the assembly, `OPENBLAS_NUM_THREADS` = 2 from the script.
- Accuracy: full resolution 11 everywhere, FUKA's recommended minimum for production; the data are what the
  stock code would give on a machine large enough for it (> 340 GB).
- Cost: no rental; iconia busy for the run (time not measured; estimate: hours to a day for the 9 → 11 stages,
  ~20 Newton steps at res 11). Not beside other jobs on iconia.

### 2. Resolution 11, 2D mode (default), on a 192–256 GB machine

```sh
NP=16 ./04_solve_bns.sh prod        # patched build, KADATH_LINSOLVE unset
```

- Memory: 2 × 67.5 + 3 + per-rank part ≈ **140–155 GB**: fits a ~200 GB machine, not iconia.
- Accuracy: same as 1. Faster factorisation than 1 (2D grid); useful if 1 turns out too slow, or if iconia is
  needed for something else.

### 3. (Convergence check, optional) Resolution 13, `KADATH_LINSOLVE=1d`, on the 256 GB rental

Settings change (a copy of `bns_0000.settings` with the resolution fixed, or `prod` with RES = 13):

```diff
-binary.res=RES
+binary.res=13
-binary.ns1.res=RES
+binary.ns1.res=13
-binary.ns2.res=RES
+binary.ns2.res=13
```

- N = 155,961; memory 194.6 GB + 16 × ~1.2 GB ≈ **210–215 GB** on 256 GB (tight; 2D mode would need 392 GB).
  The resolution goes 9 → 11 → 13 automatically (TOTAL at 9 and 11, all stages at 13).
- Accuracy: a res 11 vs 13 comparison of the ADM mass, Ω and the constraints for the paper. Only after 1 has
  given res-11 data (D23: the larger runs after the coarse one), and only if the owner wants it.

## 6. Checks before relying on it

1. **Res 9 on iconia, stock vs patched** (cheap, ~1 h each): stock should reach ~94 GB (5 × 18.7) in the first
   TOTAL Newton step in `mem.log` regardless of NP, more in later stages (the pool; this has never been measured); patched 2D at ~38 GB + per-rank part, patched
   `1d` at ~19 GB + per-rank part. The two `BNS_TOTAL…09` solutions should agree to ~10⁻¹⁰ (reader output:
   ADM mass, Ω, baryon masses). This also gives the per-rank part and the 1d/2d factorisation times.
2. Then configuration 1, with `mem.log`.
3. Correct the memory paragraph of `README.md` and the comment in `04_solve_bns.sh` (the linear model in NP is
   wrong; peak = 5 × 8N² stock, 2× or 1× patched).
4. The patch is ours, not FUKA's: record it in the data set's provenance (FUKA 34513e8 + `do_newton_lowmem.patch`,
   numerics unchanged), and offer it upstream if it works.

## Sources

- FUKA 34513e8: `src_par/do_newton.cpp` (`do_newton`: 1D build grid, `split_2d`, `pdgemr2d_`, `pdgesv_`;
  `compute_p`); `src/Space/Bin_ns/space_bin_ns.cpp` (domains, resolutions, `nbr_unknowns_from_adapted`);
  `src/Domain/{Spheric,Adapted,Bispheric}/*nbr_unknowns*.cpp` and `domain_nucleus.cpp` (`set_cheb_base`);
  `include/Solvers/bns_xcts/bns_xcts_setup.cpp`, `bns_xcts_stages.cpp`, `bns_xcts_solver_imp.cpp`,
  `bns_xcts_driver.cpp`, `bns_xcts_regrid.hpp`; `include/array.hpp` (no move constructor),
  `include/implementation/array.cpp` (memory from the pool, column-major `set(i, j)`), `include/memory.hpp`
  (`MemoryMapper`: freed blocks kept by size, never returned);
  `codes/FUKA/BNS/README.md` ("res 11 is the minimum recommended for production runs").
- ScaLAPACK (reference, `REDIST/SRC`): `pdgemr.c` (buffer sizes: "we choose the worst case, when the buffer
  sizes == the memory block sizes"), `pgemraux.c` (`mr2d_malloc`: "xxmr2d:out of memory", `memoryblocksize`).
- Papenfort, Tootle, Grandclément, Most & Rezzolla 2021, PRD 104, 024057 (arXiv:2103.09911): FUKA's method
  (Kadath, Newton–Raphson with a dense parallel solve). We did not find a stated memory requirement for
  resolution 11 in FUKA's documentation.
- Our runs: the log entries of 16–17 Dec 2026 (16 ranks on iconia, 6 ranks with the 105 GB cap, 16 and 8 ranks on
  the 256 GB rental).
