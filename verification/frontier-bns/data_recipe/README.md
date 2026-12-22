# Data recipe: the APRLDP table and the FUKA initial data of model 0000

Release 0.10's frontier reproduction reproduces Wen, Kalinani, Chabanov, Campanelli, Ciolfi & Zlochower 2026,
*Magnetic Eruption and Nucleosynthesis in GRνMHD Simulations of Spinning Neutron Star Mergers*
(arXiv:2605.30548v2), model 0000. The Author decided on 15 Dec 2026 that we make both inputs ourselves, without
asking the authors first: the APRLDP equation-of-state table (SROEOS) and the FUKA initial data. This folder is
the recipe. Nothing in it has been run yet (17 Dec 2026).

| Step | Script | Where | Time (estimate) | Memory |
|---|---|---|---|---|
| 1 | `01_build_sroeos.sh`: fetch and build SROEOS (APR fork): SNA, NSE, MERGE | iconia | 5 min | small |
| 2 | `02_make_aprldp_table.sh probe`: small tables at the lowest temperatures | iconia | minutes | small |
| 2 | `02_make_aprldp_table.sh sna nse merge check`: the table, its checks | iconia | SNA 3–8 h, NSE hours, MERGE < 1 h | < 32 GB |
| 3 | `03_build_grhayl_fuka.sh`: GRHayL (fork), FUKA and the BNS solver with GRHayL, `fuka-export` | iconia | 10–20 min | small |
| 4 | `04_solve_bns.sh test9`: the binary at resolution 9 (3.0: 16 ranks) | iconia | 3.0: ~7 min | 3.0: 28 GB |
| 4 | `04_solve_bns.sh prod`: resolution 9 → 11 (3.0: 16 ranks) | iconia | 3.0: not measured (Γ = 2: 272 s) | 3.0: not measured (Γ = 2: 26 GB) |

**FUKA version** (`FUKA_VERSION` in `env.sh`). Since the Author's decision of 18 Dec 2026 (`FUKA3_COMPARISON.md`) the
recipe uses FUKA 3.0 (release candidate, FUKA-ID/fuka pull request #19 pinned at c428d62, `$FUKA3_DIR`) unless it is
off by more than 10⁻⁴ at res 11; `FUKA_VERSION=2` runs the same steps with 2.4.5 and our low-memory patch (the
cross-check; its times and memory are the 2.4.5 notes further down and in `FUKA_MEMORY.md`: ~1 h for `test9` with 8
ranks, 1–2 days and ~140–160 GB for `prod`, or 5.5 h and 88 GB patched with `KADATH_LINSOLVE=1d` on iconia).
| 4 | `04_solve_bns.sh export`: reader, star centres, next commands for the software | either | minutes | small |

All settings (paths, commits, thread counts) are in `env.sh`; override them in the environment
(`WORK=/data/frontier ./02_make_aprldp_table.sh`). The table step and the FUKA build need no root once the packages are
installed (01 and 03 call `sudo apt-get` only if something is missing). On the pod, run 01–03 again there (the builds
use `-march=native`), copy the table, and run `04_solve_bns.sh prod`.

## What the paper says (looked up, 17 Dec 2026)

Wen et al. 2026, arXiv:2605.30548v2 (HTML), sec. II.2 *Initial data* and sec. II.3.1 *Low-density atmosphere*:

- EOS: "The initial neutron stars are modeled with the APRLDP EOS [9, 134]" (sec. II.2). [9] Akmal, Pandharipande &
  Ravenhall 1998, PRC 58, 1804; [134] Schneider, Constantinou, Muccioli & Prakash 2019, PRC 100, 025803.
- Table: "we first use the SROEOS code provided by [135, 134] to generate a table following the APRLDP model covering
  ρ ∈ [113, 1.05×10¹⁶] g cm⁻³, T ∈ [7.3×10⁻⁴, 251] MeV, and Y_e ∈ [0.005, 0.655]" (sec. II.3.1). [135] Schneider,
  Roberts & Ott 2017, PRC 96, 065802.
- Low-density extension: "We then use the method described in [66] to append values from the Timmes EOS [144] to the
  low density end of the table, extending min(ρ_EOS) to 10⁻³ g cm⁻³" (sec. II.3.1). [66] Hayashi, Fujibayashi,
  Kiuchi, Kyutoku, Sekiguchi & Shibata 2022, PRD 106, 023008 (arXiv:2111.04621), Appendix A; [144] Timmes & Swesty
  2000, ApJS 126, 501 (the Helmholtz electron–positron EOS).
- Photons: "Both the APRLDP and Timmes EOS models include a trapped photon component", ε_rad = 4σ_SB T⁴/(cρ) (eq. 5).
- Initial data: "We use the FUKA solver [109] to generate initial data from a constant temperature (T = 0.01 MeV),
  β-equilibrated slice of the 3D APRLDP EOS table"; "Each NS has a gravitational mass of M = 1.35 M⊙"; 0000 and ↑↑
  "at a coordinate separation of 45 km", ↓↓ at 55 km (sec. II.2). [109] Papenfort, Tootle, Grandclément, Most &
  Rezzolla 2021, PRD 104, 024057.
- Not stated: the table's resolution, the NSE nuclide set, the SNA→NSE transition, FUKA's resolution and stages,
  eccentricity reduction, and TOV numbers (radius, maximum mass). The paper's resolutions are those of the evolution
  (Δx = 177 m standard, 223 m low, 12 levels, sec. II.3).

## The table: what we generate and why

**Code.** "APRLDP" is the APR interaction in SROEOS restricted to its low-density phase: APR has a transition to a
high-density phase with a neutral-pion condensate; "APRLDP contains only the low density part of the APR
parametrization" (stellarcollapse.org/APREOS.html). The code is the APR fork of SROEOS,
<https://bitbucket.org/andschn/apreos> (GPLv3; the original SROEOS is <https://bitbucket.org/andschn/sroeos>; the
address github.com/aschneiderg/SROEOS does not exist). The switch is `ldp_only = .true.` in the SNA input
(`SNA/src/bulk_matter/potential.f90`: the transition density is set to 10¹⁰ fm⁻³); it was added in commit 180edd5
(12 Feb 2019), the commit of the published APR/APRLDP tables (`APRLDP_*_gitM180edd5_20190225.h5`). We use the master
tip f0fc21f (23 May 2022, "Small changes/fixes in SNA code"). The APR parameters p₁…p₂₁ in `SNA/input/list_APR.in`
equal Schneider et al. 2019, Table I; `inputs/sna/APRLDP.in` is that file with `ldp_only` and output names changed
(the script checks the rest is identical).

**"SROEOS with Timmes electrons".** Two different things carry Timmes' name here:
1. SROEOS's MERGE step adds electrons, positrons and photons with the Timmes EOS bundled in `eleos/` (Timmes & Arnett
   1999, ApJS 125, 277). Every SROEOS table has them; nothing to choose.
2. The paper's extension below 113 g/cm³ uses "the Timmes EOS [144]" = Timmes & Swesty 2000 (the Helmholtz table
   EOS), by Hayashi et al.'s method. This is a separate post-processing step, not part of SROEOS (see
   [The low-density extension](#the-low-density-extension-not-yet-scripted)).

**Grid** (`inputs/merge/space.in`). SROEOS's standard resolution, 30 points per decade in n and T and ΔY_e = 0.01
(Schneider, Roberts & Ott 2017, Table VI), anchored at the repository's upper ends (log₁₀ n = 0.801, log₁₀ T = 2.399).
With those anchors the paper's ranges come out on grid points: 114.4 g/cm³ (paper 113) to 1.059×10¹⁶ (paper 1.05×10¹⁶;
SROEOS converts with the neutron mass), 7.34×10⁻⁴ MeV (paper 7.3×10⁻⁴) to 250.6 MeV (paper 251), Y_e 0.005–0.655.
Final grid 420 × 167 × 66. SROEOS's standard tables stop at T = 10⁻³ MeV (Table VI) and the published APR tables at
10⁻² MeV (133 temperatures), so the paper's table was made with an extended range, as ours.

**Build route.** SNA (liquid drop, APR) at twice the resolution: n 10⁻⁶·² … 10¹ fm⁻³, T 10⁻³·² … 10²·⁵ MeV,
Y_e 0.0049 … 0.6649 every 0.005 (433 × 343 × 133). NSE with 3335 nuclides (as the published `APRLDP_3335` table):
n 10⁻¹³·³ … 10⁻¹ fm⁻³, same T and Y_e (739 × 343 × 133). MERGE: transition n_t = 10⁻³ fm⁻³, δ = 0.33, tolerance
10⁻³ (the APR repository's `MERGE/input/transition.in`). The User Guide (sec. 2) asks for many cores and ≥ 32 GB and
says "a few hours using 20 CPU cores to build the default SNA table". The NSE README calls −3 < log₁₀T < 2.5 "safe" and
warns that the code gets slower at low T; our lowest decade goes beyond that, hence the `probe` stage first.

**Format.** MERGE writes the stellarcollapse.org HDF5 layout with the extra SRO quantities: `pointsrho/temp/ye`,
`logrho`, `logtemp`, `ye`, `energy_shift`, `logpress`, `logenergy`, `entropy`, `muhat`, `mu_n`, `mu_p`, `mu_e`,
`munu`, `dedt`, `dpdrhoe`, `dpderho`, `gamma`, `cs2`, `Xn/Xp/Xa/Xh`, `Abar/Zbar`, … (`MERGE/src/write_table.F90`).
The software's reader (`solver/src/eos/tabulated.rs` on `feat/tabulated-eos`) needs `pointsrho/temp/ye`, `logrho`,
`logtemp`, `ye`, `energy_shift`, `logpress`, `logenergy`, `dpdrhoe`, `dpderho`, `mu_e`, `mu_p`, `mu_n`; GRHayL also
reads `munu`, `cs2`, `entropy`, `gamma`, `muhat`, `dedt`, `r`, `X*`, `Abar`, `Zbar`. SROEOS defines its `cs2`
differently from O'Connor & Ott (User Guide sec. 7); neither the software nor GRHayL's β-equilibrium uses it, but
GRHayL reads it.

## Checks on the table (`02_make_aprldp_table.sh check` → `tools/check_table.py`)

1. All datasets the software and GRHayL read are present; no NaN/inf in any dataset.
2. Ranges and spacing against the paper (above); axes uniform.
3. `munu` = `mu_e + mu_p − mu_n` everywhere. GRHayL's β-equilibrium reads `munu`; the software forms
   μ_e + μ_p − μ_n. They must agree or the two codes start from different Y_e.
4. The cold β-equilibrium slice at T = 0.01 MeV, built as GRHayL builds it (first sign change of μ_ν along Y_e,
   secant; linear in log T): Y_e, p, ε, h = 1 + ε + p/ρ at 10³ … 2×10¹⁵ g/cm³; p(ρ) monotone; density nodes with no
   sign change (GRHayL then takes Y_e,min, the software the node of smallest |μ_ν|; any such node is a place where
   the two initial Y_e differ).
5. TOV mass–radius of that slice, in two conventions (investigation of 18 Dec 2026):
   - **The paper's convention.** Schneider et al. 2019 (arXiv:1901.09652 v1), Table III, matches the table only with
     the table's `energy_shift` (20 MeV per baryon) left inside the energy density: then M_max = 2.212 M⊙,
     n_c(1.4) = 2.85 n_sat, P_c(1.4) = 67.6 MeV fm⁻³, y_c = 0.110 and R₁.₄ = 12.18–12.26 km (depending on where the
     surface is put, which the paper doesn't say), all as in Table III. Fitting the shift to M_max alone gives
     20.6 ± 0.3 MeV. Table III's APRLDP R_max (9.88 km) is swapped with the APR column: the paper's own figure
     (mr_M.pdf, read from its vector paths) peaks at 2.212 M⊙ and 10.41 km. The script checks this convention (it tests
     that our EOS is the paper's EOS).
   - **The physical TOV** (shift subtracted, as it must be: ε is then measured from the neutron mass, and E/A − m_n =
     −9.35 MeV at 10⁴–10⁶ g/cm³, as for iron-group nuclei): M_max = 2.248 M⊙ at 10.63 km, R₁.₄ = 12.478 km,
     R(1.35) = 12.50 km with M_b = 1.490 M⊙. Wen et al. 2026 support these: their Ω_K ≈ 1.02 kHz and f₀ ≈ 2.37 kHz
     for the 1.35 M⊙ star (Doneva et al. relations) correspond to R(1.35) = 12.44–12.56 km; the shifted EOS would
     give 12.20–12.28 km. Checked with an independent integrator (DOP853, rtol 10⁻¹⁰) as well as the script's own.
   The script flags more than 0.05 km in R₁.₄ or 0.01 M⊙ in M_max from these numbers. It also prints the 1.35 M⊙ star
   (radius, baryon mass, central density) to compare with FUKA's isolated solution in the BNS log. (The TOV integrator
   was checked on a Γ = 2, K = 100 polytrope: M_max = 1.637, R(1.4) = 14.15 km, the known values.) The published
   APRLDP tables on stellarcollapse.org could not be downloaded on 18 Dec (their links answer 404), so ours was not
   compared with them directly.
6. The software's own reader: `NR_EOS_TABLE=… cargo test --release -p numerical-relativity --lib real_table --
   --ignored --nocapture` (on `feat/tabulated-eos`): ranges, cold slice, TOV stars, non-monotone ε(T) nodes,
   primitive-recovery round trips.
7. Optional: `REF_TABLE=…/APRLDP_3335_rho393_temp133_ye66_gitM180edd5_20190225.h5 ./02_make_aprldp_table.sh check`
   compares the cold slice with the published table (stellarcollapse.org/APREOS.html; its download links at Stockholm University
   answered 404 to a script on 17 Dec 2026, a browser may work). Different grid (393 × 133 × 66, T ≥ 0.01 MeV), same
   physics: differences should be at the interpolation level.

## The low-density extension (not yet scripted)

SROEOS cannot go below n = 10⁻¹⁴ fm⁻³ (16.7 g/cm³): `CHECK_RANGE_DP('Log10n_min', …, -14, 1)` in all three codes'
`read_input`. The paper extends to 10⁻³ g/cm³ by Hayashi et al. 2022, Appendix A (eqs. A1–A7), with the Timmes EOS
(electrons/positrons of any degeneracy, an ideal gas of nuclei, radiation):

- ε_nuc(ρ, T, Y_e) := ε_table(ρ, T, Y_e) − ε_Timmes(ρ, T, Y_e, μ̄_table(ρ, T, Y_e)) (μ̄: mean molecular weight of the
  nuclei; ε_nuc holds the binding and Coulomb energy);
- below the table: ε(ρ, T, Y_e) = ε_Timmes(ρ, T, Y_e, μ̄_table(ρ*, T*, Y_e)) + ε_nuc(ρ*, T*, Y_e), with
  ρ* = max(ρ, ρ_min), T* = max(T, T_min); X_i, Z̄, Ā frozen at (ρ*, T*, Y_e); all other quantities (pressure, …) from
  the Timmes EOS directly. Continuous ε at ρ_min; not strictly thermodynamically consistent (they argue harmlessly).

It is not needed for the table checks or for FUKA (the stars' surfaces lie far above 114 g/cm³), but it is for the
evolution's atmosphere: Wen et al. use ρ_atm = 6.17×10⁴ g/cm³ inside 74 km, falling as r⁻⁶ down to min(ρ_EOS)
(eq. 4, after Kalinani et al. 2026). With our table the floor stops falling at 114 g/cm³ beyond ≈ 210 km; with theirs
it reaches 10⁻³ g/cm³ only beyond ≈ 1400 km. The ejecta they follow reach ~10⁴ km (Fig. 13). Writing the extension is
a separate small task (a script on the merged table plus a Timmes implementation: the public Helmholtz code from
F. X. Timmes's site, or the Timmes & Arnett routines already in `eleos/`); to be decided with the coarse run (D23).

## FUKA

**Build** (`03_build_grhayl_fuka.sh`). GRHayL from S. Tootle's fork, <https://github.com/samueltootle/GRHayL>,
branch `additional_eos_tools` (tip 3ffdd51, 15 May 2025), configured with HDF5 and installed in `$GRHAYL_ROOT`.
This fork is required: FUKA (34513e8 and 3.0) calls the tabulated functions with the fork's signatures (they return
`double`); upstream GRHayL main (12 Dec 2026) returns `ghl_error_codes_t` from the same functions. The fork installs
`libgrhayl.so` and `include/grhayl/`, while FUKA looks for a library `ghl`, for `include/ghl.h` (`find_path`) and
includes `<ghl/ghl.h>`: the script adds three symlinks and passes `-DGRHAYL_INCLUDE_DIR=$GRHAYL_ROOT/include`. Then,
with an rpath (no `LD_LIBRARY_PATH`):

- **FUKA 3.0** (default): in `$FUKA3_DIR` at c428d62, the normal library with MPI, MUMPS 5.9.2 (64-bit METIS,
  ParMETIS, Scotch), netlib ScaLAPACK and OpenBLAS from spack, and GRHayL, and the BNS solver (kept if already built
  with GRHayL; `REBUILD_FUKA3=1`). The script asks spack for the prefixes (`MUMPS_ROOT`, `METIS_ROOT`, `PARMETIS_ROOT`,
  `SCOTCH_ROOT`, or set them) and passes `SCALAPACK_LIBRARIES` and `LAPACK_LIBRARIES` (spack's, one BLAS for FUKA and
  MUMPS; see `FUKA3_COMPARISON.md`, "Building it", for the two failures this avoids). Then the exporter-only library
  (`-DKADATH_EXPORTER_ONLY=ON`: no MPI, ScaLAPACK or MUMPS) in a git worktree `$FUKA3_EXPORT_DIR` at the same commit
  (the solvers need the normal library's memory pools, so the two live apart), and `tools/fuka-export` against it
  (`find_package(Kadath)`; GRHayL follows the library) as `$WORK/bin/fuka-export-v3`.
- **FUKA 2.4.5** (`FUKA_VERSION=2`): the library in `$FUKA2_DIR` with our low-memory patch, rebuilt with
  `-DGRHAYL_EOS=ON -DGRHAYL_ROOT=…`, its BNS solver, and `fuka-export` as `$WORK/bin/fuka-export-v2`. The previous
  library and BNS binaries are kept (`lib/libkadath.a.no-grhayl`, `bin/Release.no-grhayl`); the GRHayL build still
  does polytropes.

**The origin of the exported data.** FUKA 3.0's exporters put the evolution origin at the binary's centre of mass
(the evolution point (x, y, z) is Kadath's (x − com, y + comy, z)); 2.4.5's BNS exporter took (x − com, y − comy, z).
`fuka-export` writes the star centres by the same rule as the values, so each version's centres and values agree, and
the values file states the version. After ECC_RED (`comy` ≠ 0) the two versions' stars differ by 2 comy in y for the
same solution: take `centres.toml` from the `fuka-export` that writes the values (the guide's FUKA chapter, "The
origin").

**Configuration** (`fuka/bns_0000.settings`, applied by `tools/edit_info.py` to the `initial_bns.info` that `solve`
writes on its first call):

| FUKA key | value | source |
|---|---|---|
| `binary.ns1/ns2.madm` | 1.35 | gravitational mass 1.35 M⊙ (sec. II.2); FUKA's `madm` is the isolated ADM mass |
| `binary.ns1/ns2.chi` | 0 | model 0000, non-spinning |
| `binary.distance` | 30.47712 | 45 km coordinate separation / 1.4765177 km (FUKA's unit, Cactus G M⊙/c²) |
| `eostype`, `eosfile` | `grhayl_eos_tabulated`, `aprldp.stellarcollapse` (absolute path) | `include/EOS/FUKA_EOS_Utilities.hh` |
| `T_beta` in `aprldp.stellarcollapse` | 0.01 | "T = 0.01 MeV, β-equilibrated slice" |
| `sequence_settings.initial_resolution` | 9 | solve at 9, regrid |
| `binary.res`, `ns*.res` | 11 | FUKA BNS README: "res 11 is the minimum recommended for production runs" |
| `sequence_controls.checkpoint` | on | long run |

Stages are FUKA's defaults (TOTAL, ECC_RED with 3.5PN estimates of Ω and ȧ, TOTAL_BC; the final files are
`BNS_ECC_RED.aprldp.<distance>.<chi1>.<chi2>.<Mtot>.q<q>.r11.info/.dat` with FUKA 3.0, `BNS_ECC_RED.aprldp.<distance>.….11.info/.dat` with
2.4.5). The configuration keys are the same in both versions. `aprldp.stellarcollapse` follows FUKA's
`eos/dd2.stellarcollapse`; `rho_atm = 1e-15` (6.2×10² g/cm³) lies above the table's lowest density; GRHayL raises a
`rho_min` below the table to the table's.

**Memory and ranks (FUKA 2.4.5).** With FUKA 3.0's sparse solver memory is no longer the limit (28 GB for the APR
model at res 9 with 16 ranks; `04_solve_bns.sh` defaults to 16 ranks, one thread each, `OMP_NUM_THREADS=1`,
`OPENBLAS_NUM_THREADS=1`, and drops our 2.4.5 patch's `KADATH_LINSOLVE=1d`, which 3.0 would refuse: its own values
are `krylov`, the default, `mumps` and `scalapack`). For 2.4.5: resolution 11 is limited by memory. Given: 21 GB per rank with 6 ranks on iconia (~126 GB,
more than iconia's 122 GB), and ScaLAPACK's redistribution ran out of memory with 16 ranks on 256 GB. So the total
grows with the number of ranks (each rank keeps its own spectral space and equations besides its share of the
Jacobian). A linear model through the two observations, M(NP) ≈ A + B·NP with B > 13 GB and A < 48 GB, gives
~90–100 GB at 4 ranks, ~140–160 GB at 8, ~170–200 GB at 10, ~190–230 GB at 12. **Recommendation: 8 ranks on the
256 GB pod** (≈ 100 GB margin for the redistribution peak; 10 at most); on iconia only 4 ranks, slow and with little
margin, so not while other runs share the machine. Resolution 9 (`test9`) needs much less matrix memory, but the
per-rank part is unknown: start it with 8 ranks on iconia and read `mem.log`. `04_solve_bns.sh`
logs the machine's memory every 30 s (`mem.log`) to correct the model after the first run.

**Speed (FUKA 2.4.5).** Each Newton step factors a dense Jacobian with ScaLAPACK on top of the system BLAS. On Debian/Ubuntu
`libblas.so.3` is the reference BLAS unless OpenBLAS is installed (`libopenblas-dev`, which takes over through
update-alternatives); this can be an order of magnitude in the factorisation. The script sets
`OPENBLAS_NUM_THREADS = cores / ranks` so 8 ranks still use 32 cores there. Check `ldd …/solve` (printed) on both
machines. Run times are not measured yet: roughly an hour for `test9` (8 ranks), one to two days for `prod`.

**After FUKA.** `04_solve_bns.sh export` runs the reader (baryon masses, ADM mass, Ω, centres) and
`fuka-export --centres` (the binary of the selected FUKA version), and prints the software's next commands
(`roemer fuka-points`, `fuka-export`, `roemer check`); see the guide's FUKA chapter (`docs/guide/src/fuka.md`). The import refuses a
table whose cold slice isn't at FUKA's `T_beta` and pressure differences above `eos_tolerance` (10⁻²).

## Open questions

1. **Where FUKA puts the stellar surface.** FUKA's NS surface is h = 1 (log h = 0), and its GRHayL bridge clamps
   h < h_min of the cold slice. With ε measured from the free-neutron mass (SROEOS, like all stellarcollapse tables),
   h = 1 + ε + p/ρ = μ_B/m_n for cold β-equilibrated matter, which is below 1 in the outer crust and reaches 1 near
   neutron drip (~4×10¹¹ g/cm³). If so, FUKA's stars end there and the outer crust (≲10⁻⁵ M⊙, a few hundred metres)
   is missing from the data, with a density jump at the surface that the import fills with atmosphere. FUKA's own
   example table is called `SLy4_3335_rho391_temp163_ye66_adjusted.h5`, which suggests a modified table. `check`
   prints where h crosses 1 and the 1.35 M⊙ star cut there; compare with FUKA's isolated solution. What Wen et al. did
   is not stated. Options: accept (the evolution's atmosphere at 6.17×10⁴ g/cm³ is below drip anyway), or give FUKA a
   copy of the table with a shifted energy reference (affects only FUKA's ε; the import then compares pressures only).
2. **Resolution of the table, the NSE nuclide set and the SNA→NSE transition**: not in the paper; we use SROEOS's
   standard resolution, 3335 nuclides and the APR repository's transition (n_t = 10⁻³ fm⁻³). The published
   `APRLDP_3335` table's embedded input files (Formaline: datasets `SNA-space.in`, `NSE-space.in`, … ; extract with
   `formaline_extract/`) would settle the transition and nuclide set if the table can be downloaded.
3. **Convergence at T < 10⁻³ MeV** (SNA and NSE) and **failed points**: the `probe` stage; SROEOS marks failures in its
   logs.
4. **The low-density extension** (above): needed for the evolution's far atmosphere, not for the initial data.
5. **FUKA stages**: eccentricity reduction is not mentioned in the paper; FUKA's default ends with ECC_RED (3.5PN Ω and
   ȧ). We keep the default and record Ω, ȧ and the ADM mass for the comparison.
6. **Memory model** from two observations only; to be corrected with `mem.log` of the first resolution-11 run.
7. **`fuka-export`** was built and run with 2.4.5 on a Γ = 2 binary (16 Dec 2026); against FUKA 3.0 it builds
   with the exporter-only library (18 Dec 2026, on the laptop, without GRHayL) and has not yet been run on 3.0 data.

## Sources

- Wen, Kalinani, Chabanov, Campanelli, Ciolfi & Zlochower 2026, arXiv:2605.30548v2: sec. II.2 (initial data, EOS
  choice, masses, separation, FUKA, T = 0.01 MeV), sec. II.3 (resolutions), sec. II.3.1 (table ranges, SROEOS, Timmes
  extension, photons, eqs. 4–6).
- Schneider, Roberts & Ott 2017, PRC 96, 065802, arXiv:1707.01527: Table VI (standard ranges: log₁₀n −12.2…0.8, 391;
  log₁₀T −3.0…2.4, 163; y 0.005…0.655, 66), sec. VII A (SNA→NSE transition); stellarcollapse.org/SROEOS.html.
- Schneider, Constantinou, Muccioli & Prakash 2019, PRC 100, 025803, arXiv:1901.09652: Table I (APR p₁…p₂₁; LDP
  i = 1…13), Table III (cold NS properties, APRLDP column), sec. III (M_max, R₁.₄); stellarcollapse.org/APREOS.html
  (code, published tables, "APRLDP contains only the low density part").
- SROEOS/APR code, bitbucket.org/andschn/apreos at f0fc21f: `README.md`, `User_Guide/User_Guide.tex` (sec. 2
  requirements and timing; MERGE input/output; output datasets), `SNA/input/list_APR.in`, `SNA/src/bulk_matter/potential.f90`
  (`ldp_only`), `*/src/read_input/read_input.F90` (grid rules and the 10⁻¹⁴ fm⁻³ limit),
  `MERGE/input/transition.in`, `NSE/README.md` (safe ranges), `eleos/README.md` (Timmes & Arnett 1999).
- Hayashi et al. 2022, PRD 106, 023008, arXiv:2111.04621v2: Appendix A (extension with the Timmes EOS).
- Timmes & Swesty 2000, ApJS 126, 501; Timmes & Arnett 1999, ApJS 125, 277.
- FUKA, bitbucket.org/fukaws/fuka at 34513e8: `codes/FUKA/BNS/README.md` (configuration, stages, resolution),
  `codes/FUKA/BNS/src/solve.cpp`, `eos/README.md` and `eos/dd2.stellarcollapse` (3D table parameter file),
  `include/EOS/FUKA_EOS_Utilities.hh` (`grhayl_eos_tabulated`), `include/EOS/ghl_eos_helpers/ghl_tabulated_helpers.hpp`
  (h clamping, β-slice), `include/EOS/standalone/EOS_parfile_parser.hpp`, `Cmake/FindGRHAYL.cmake`.
- GRHayL fork, github.com/samueltootle/GRHayL `additional_eos_tools` at 3ffdd51: `configure` (library name, install
  layout), `GRHayL/EOS/Tabulated/NRPyEOS_tabulated_compute_Ye_of_rho_beq_constant_T.c` (β-equilibrium from `munu`),
  `NRPyEOS_read_table_set_EOS_params.c` (datasets read), `GRHayL_Core/initialize_eos.c` (bounds).
- FUKA 3.0 release candidate, github.com/FUKA-ID/fuka pull request #19 (`release/v3.0.0` at c428d62):
  `RELEASE_NOTES.MD` (upgrading, exporter origin, exporter-only library, file names), `installation.md` (MUMPS,
  exporter-only library), `include/FUKA_Solvers/BNS_XCTS/utilities/BNS_XCTS_exporter.hpp`,
  `src/Utilities/Exporters/cfms_bns_exporter.cpp`, `Cmake/KadathConfig.cmake.in`, `Cmake/KadathDependencies.cmake`.
- The software: `docs/guide/src/fuka.md` and `tools/fuka-export/`; `solver/src/eos/tabulated.rs`
  on `feat/tabulated-eos`.
