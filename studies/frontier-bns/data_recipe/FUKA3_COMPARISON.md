# FUKA 3.0 RC against 2.4.5 on our cases (18 Dec 2026)

FUKA 3.0 release candidate: FUKA-ID/fuka pull request #19 (`release/v3.0.0` at c428d62, 10 Dec 2026), built on iconia
(Ryzen, 32 threads, 122 GB, one machine) with MUMPS 5.9.2 and 64-bit METIS 5.1.0 / ParMETIS 4.0.3 / Scotch 7.0.18 from
spack, netlib ScaLAPACK 2.2.3 and OpenBLAS 0.3.34 (spack), OpenMPI 5.0.10 (system), GRHayL (our install). The
reference is FUKA 2.4.5 (34513e8) with our low-memory patch (`fuka/do_newton_lowmem.patch`, 1d mode), or stock.
Every run: 16 MPI ranks, one thread each, the same input files as the 2.4.5 run, a 105 GB memory cap.
Memory is the machine's used memory (`free -g`) at its peak. Logs: iconia `~/fuka/runs/fuka3_cmp/`.

## Results

| case | quantity | 2.4.5 | 3.0 (Newton–Krylov) | relative difference |
|---|---|---|---|---|
| Γ = 2, res 9 | Ω | 0.0091171601 | 0.0091208686 | 4.1·10⁻⁴ |
| | M_ADM, M_b | 1.5150, 1.6251970 | 1.5150, 1.6251970 | < 10⁻⁹ |
| | time, memory | hours (stock, reference BLAS) | 261 s, 11 GB | |
| Γ = 2, res 9 → 11 | Ω at res 11 | 0.0091146833 | 0.0091146658 | **1.9·10⁻⁶** |
| | time, memory | 5.5 h, 88 GB (patched; stock needs ~338 GB) | **272 s, 26 GB** | |
| APRLDP, res 9 | Ω | 0.0087021044 | 0.0087024699 | 4.2·10⁻⁵ |
| | M_b at M_ADM = 1.35 | 1.4864789 | 1.4859409 | 3.6·10⁻⁴ |
| | time, memory | 3 h 33 min, 18 GB (patched) | **392 s, 28 GB** | |

**Krylov against the exact sparse solve** (3.0, `KADATH_LINSOLVE=mumps`, Γ = 2 res 9, same inputs): Ω
0.00912086859028 against 0.00912086858980 (5·10⁻¹¹), M_ADM to 3·10⁻¹⁴. Krylov 261 s, MUMPS direct 691 s. So
Newton–Krylov gives the exact Newton solution.

**3.0 against 2.4.5.** At res 9 the orbital frequency differs by 4·10⁻⁴. That is the res-9 truncation error of two
different setups: 3.0 builds the stars with the 3D XCTS solver and uses BBH's regrid rule (`REXT = 2 DIST`), per its
release notes. At res 11 the two agree to 1.9·10⁻⁶, so they converge to the same solution. For the APR table, the
baryon mass of the 1.35 M⊙ star differs by 3.6·10⁻⁴ at res 9 (the same truncation effect, untested at res 11).

**The dense path of 3.0** (`KADATH_LINSOLVE=scalapack`) runs out of memory at the 105 GB cap already at res 9, at the
start of the TOTAL stage (N = 48,027), as 2.4.5 does without our patch: expected, since that path is unchanged.

## Building it (what needed care on Ubuntu 26.04)

- GRHayL: `find_path(GRHAYL_INCLUDE_DIR NAMES ghl.h …)` wants `include/ghl.h`, while the sources include
  `<ghl/ghl.h>`. Our install has `include/ghl/ghl.h`; a link `include/ghl.h -> ghl/ghl.h` and
  `-DGRHAYL_INCLUDE_DIR=$GRHAYL_ROOT/include` satisfied both.
- ScaLAPACK: `find_package(scalapack CONFIG)` picked up a ScaLAPACK CMake config whose link interface needs
  `MPI::MPI_C`, which Kadath doesn't load (it finds MPI for CXX only), so a `try_run` failed. Giving
  `-DSCALAPACK_LIBRARIES=…/libscalapack.so -DLAPACK_LIBRARIES=…/libopenblas.so` (both spack, the ones MUMPS links)
  avoided it.
- One BLAS only: linking the system ScaLAPACK (which pulls the system's `libblas.so.3`, here the OpenBLAS alternative)
  together with spack's MUMPS (spack's OpenBLAS) built fine but failed at start-up with
  `undefined symbol: sgemv_thread_n`. Using spack's ScaLAPACK and OpenBLAS for FUKA too fixed it.

## For our frontier study

FUKA 3.0 would make the res-11 APR data a matter of minutes instead of hours, and res 13 feasible on one machine. It is
still a release candidate. **The Author's decision (18 Dec 2026):** the study's data come from 2.4.5 with our patch;
3.0 solves the same model at res 11 as an independent check.

**Update (18 Dec 2026, afternoon; the Author):** FUKA 3.0 is used going forward unless it is significantly off: the APR
model at res 11 is solved with both versions, and 3.0 is adopted if Ω, M_ADM and M_b agree within 10⁻⁴ relative
(criterion set before the result). The study's data then come from 3.0 (pinned commit; res 11 production, res 13 as a
convergence check), with 2.4.5 as a cross-check.

**Result (18 Dec 2026, evening):** APRLDP model 0000 at res 11, TOTAL stage, 3.0 against 2.4.5 + patch: Ω 0.0087041089 vs
0.0087041072 (1.9·10⁻⁷ relative), M_ADM to 5·10⁻¹¹, M_b to 1.5·10⁻⁹: far inside the 10⁻⁴ criterion. **FUKA 3.0 is adopted.**
3.0 then also solved ECC_RED at res 11 (Ω 0.0087643732), in 35 minutes in all, beside the 2.4.5 run. Like-for-like needs the
stars and the binary at the same resolution: with res-11 stars and the binary starting at res 9, 3.0's first binary
Newton step has a non-finite residual (2.4.5 runs that configuration); with res-9 stars the baryon mass is the res-9
star's (1.48594 instead of 1.48977).
