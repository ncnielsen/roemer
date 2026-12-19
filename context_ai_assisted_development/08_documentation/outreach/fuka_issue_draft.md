# FUKA contribution: issue and pull request (drafts, 17 Dec 2026)

Status: **sent by the Author by email, 18 Dec 2026, ~07:05** (to the FUKA maintainer, cc Kadath's). Await their reply before any pull request. **Reply (18 Dec):** the maintainer pointed to FUKA 3.0 (FUKA-ID/fuka PR #19, sparse Newton solvers), which removes the dense Jacobian. We compared it with 2.4.5 on our cases (FUKA3_COMPARISON.md) and the Author sent the results and three build notes as feedback (18 Dec, ~10:24); our patch is withdrawn, no pull request. **Maintainer's answer (18 Dec, ~10:37):** thanks for the testing; the GRHayL environment fixes go in with a pending PR that updates to GRHayL's latest API; a note on consistent BLAS/ScaLAPACK ABI will be added. Closed on our side. The Author reads, edits and sends both himself (D13: every outreach by hand).
Send the issue first; open the pull request only if the maintainers want it.
Where: **by email** (18 Dec: FUKA's Bitbucket issue tracker is not public: the issues page answers 404 and the
issues API 410). FUKA's README names Samuel D. Tootle (tootle@itp.uni-frankfurt.de) as FUKA's maintainer and Philippe
Grandclément (philippe.grandclement@obspm.fr) as Kadath's; `do_newton` is Kadath code, so To: Tootle, Cc: Grandclément,
with the patch attached. A pull request on Bitbucket only if they ask for one. Upstream HEAD on 17 Dec 2026 is still 34513e8,
the version the patch was made and tested against.

Validation filled in 18 Dec, 01:50 (patched res 9 of 18 Dec against the stock res 9 of 16 Dec, same inputs).
Open: a stock rerun with OpenBLAS (17 Dec, 23:46) crashed with a segfault at the first linear solve (exit 139,
5 s in); the cause is unknown, so it isn't mentioned in the issue. Look into it before sending, in case it's
something the maintainers should hear about too.

---

## 1. The issue

**Title:** BNS at resolution 11 needs ~340 GB: `do_newton` holds five copies of the dense Jacobian

Hello,

Thank you for FUKA. I'm using it to make binary neutron star initial data, and ran into a memory limit at
resolution 11 that I think is worth reporting, together with a small fix that worked for me.

**What happens.** At `binary.res = 11` the TOTAL stage has N = 91,864 unknowns (the solver prints
"DOF / rank = 91864 x 91864 / 16"), so one copy of the dense Jacobian is 8N² = 67.5 GB. The run fails
whatever the number of MPI ranks:

| machine | ranks | how it failed |
|---|---|---|
| 122 GB | 16 | killed by the kernel while building `J_in` |
| 122 GB, 105 GB cap | 6 | killed at the cap while building `J_in` (21 GiB per rank) |
| 256 GB | 16 and 8 | `xxmr2d:out of memory` in `pdgemr2d` |

**Why, as far as I can tell** (FUKA 34513e8, `src_par/do_newton.cpp`). During a Newton step these are alive
at the same time:

1. `col_J`, a `std::vector<Array<double>>` with this rank's columns: 1 copy. It is never released before the
   end of the function, and since `Array` has no move constructor, the vector copies all columns so far each
   time it grows.
2. `J_in`, the same columns in block-cyclic layout: 1 copy.
3. `J`, the matrix on the 2D grid for `pdgesv`: 1 copy.
4. `pdgemr2d`'s send and receive buffers. ScaLAPACK sizes them for the worst case, the whole local block
   (`REDIST/SRC/pdgemr.c`, `memoryblocksize`): 2 copies.

That's 5 × 8N² = **338 GB at res 11** (94 GB at res 9, 973 GB at res 13). The total doesn't depend on the
number of ranks, only how it's split.

There is also a second effect (I saw in the README that the pools can be turned off with `-DDEFAULT_KAD_MEM`,
which would avoid this one, but not the five copies). `col_J`, `J_in` and `J` are `Array`s, so their memory comes from
`MemoryMapper`, which keeps freed blocks by size and never returns them. When the next stage or resolution has a
different N, its matrices are allocated anew while the old ones stay resident. I believe this is also why a
res-9 run of ours once aborted at the start of TOTAL on a 122 GB machine: about 41 GB still held from the
fixed-Ω stage plus 94 GB for TOTAL.

**A fix that keeps the numerics.** A change to `System_of_eqs::do_newton` only (patch attached):

- Each column from `do_col_J` is written straight into `J_in`, so there's no `col_J`. `J_in` and `J` are plain
  `std::vector<double>` (the same column-major layout), so their memory goes back to the system after the step.
- Opt-in, with `KADATH_LINSOLVE=1d`: `pdgesv` factorises the matrix on the 1 × nproc grid it was built on, with
  no redistribution. Peak ≈ **1 copy** of the matrix. The solution and `info` are broadcast from rank 0.
- Default: the 2D grid as before, but `pdgemr2d` moves the matrix in chunks of 256 × nproc columns. Peak ≈
  **2 copies** + a few GB.
- `ipiv` gets N + 256 entries; with one rank the stock N is too short for `pdgesv`.

It is the same Jacobian, the same right-hand side and the same LU with partial pivoting; only the distribution
of the matrix differs.

**Measured** (Γ = 2 polytrope, K = 123.6411, q = 1, separation 30.47, 16 ranks, OpenBLAS, one machine with
122 GB, `KADATH_LINSOLVE=1d`):

- The res 9 → 11 run completed: peak 88 GiB (`free -g`) under a 105 GB cap, about 5.5 hours.
- Per Newton step at res 11: building the Jacobian 5,030–5,260 s, `pdgesv` 1,360–1,420 s.
- Result at res 11: Ω = 0.0091146833 (res 9: 0.0091171601), quasi-local M_ADM = 1.4916586 per star (res 9:
  1.4916868), M_b = 1.6251970.
- Stock against patched (1d) at res 9, same inputs: Ω = 0.0091171600727 against 0.0091171600721 (relative
  difference 6·10⁻¹¹), quasi-local M_ADM 1.49168675994 against 1.49168675995 (5·10⁻¹²), M_ADM and M_b equal to
  all printed digits. That is round-off; the stock run used the reference BLAS, the patched run OpenBLAS.

I haven't measured the 2D chunked mode at res 11 (it needs ~150 GB).

Would you be interested in this as a pull request on Bitbucket? I'm happy to change it to fit your conventions, for example
a key in the config file instead of an environment variable, or the 1d path as an automatic fallback when the
matrix wouldn't fit.

Best regards,
Niels Christian Nielsen

---

## 2. The pull request (only after a yes on the issue)

**Title:** do_newton: one or two copies of the Jacobian instead of five (opt-in 1d solve)

**Description:**

This changes `System_of_eqs::do_newton` (`src_par/do_newton.cpp`) only, as discussed in #[issue number].

- The `col_J` vector is gone: each column from `do_col_J` is written straight into the block-cyclic `J_in`.
- `J_in` and `J` are `std::vector<double>` instead of `Array<double>`, so they don't stay in `MemoryMapper`'s
  pool after the step.
- `KADATH_LINSOLVE=1d` (Newton–Raphson only): `pdgesv` on the 1 × nproc build grid, with no `pdgemr2d`. Peak
  about 1 × 8N².
- Default: the 2D grid as before, with `pdgemr2d` in chunks of 256 × nproc columns. Peak about 2 × 8N² instead
  of 5 × 8N².
- `ipiv` has N + 256 entries.
- The solver prints `Linear solve: 1d grid, …` or `2d grid, …`, so the mode can be read in the log afterwards.

The numerics are unchanged: same Jacobian, same right-hand side, same LU with partial pivoting.

**Tested:**

- Res 9, stock against patched (1d), same inputs: Ω agrees to 6·10⁻¹¹ relative, the quasi-local ADM mass to
  5·10⁻¹², M_ADM and M_b to all printed digits.
- The BNS res 9 → 11 run, 1d mode, 16 ranks: completes at 88 GiB peak. The stock code needs about 338 GB.

**Not tested:**

- the 2D chunked mode at res 11;
- other solvers (BH, BBH, BHNS), which share `do_newton`;
- builds with 64-bit ScaLAPACK integers.

**Limit to know:** with reference ScaLAPACK (32-bit integers) each rank's local part must stay below 2³¹
numbers. In 1d mode that means NP ≥ 4 at res 11 and NP ≥ 12 at res 13.

---

## Optional addition to the email (18 Dec, 03:30; the Author decides)

The crash of the stock rerun is not OpenBLAS: stock also crashes with the reference BLAS forced
(LD_LIBRARY_PATH), and when started exactly as on 16 Dec (no memory scope, no BLAS settings). The crashes are
intermittent and early, with little memory in use (649 MB peak): SIGSEGV at the start of the first TOTAL Newton step
(twice), SIGABRT before it (once). The stock binary is unchanged since 15 Dec and no relevant system package changed.
The first stock attempt of 16 Dec (`solve_try1.log`) also aborted at the start of a Newton step; the second attempt
went through. So stock started 5 times and went through once, while the patched build started 4 times (1d and
2d modes) and never crashed. The cause is unknown (no debug build). A possible sentence for the email, after "Measured":

> Without the patch the solver also aborted intermittently for me at the start of a Newton step (a segfault or an
> abort within seconds, with almost no memory in use; 4 of 5 starts on the same input). With the patch it never did
> (4 starts), but I haven't found the cause, so this may be unrelated to the change.

## Notes for the Author (not to send)

- Our software and the study are not mentioned. The issue is about FUKA only, which is the right tone for a
  first contact. If they ask what it's for, the frontier study (Wen et al. 2026 reproduction) can be named then.
- The patch file to attach: `studies/frontier-bns/data_recipe/fuka/do_newton_lowmem.patch` (199 lines,
  `git apply`-able on 34513e8).
- Timings with reference BLAS (before OpenBLAS was installed) aren't quoted. They were 1,850 s per
  factorisation at res 9, which would mislead about FUKA's speed.
- Licence: FUKA is GPL-3.0; a contribution falls under it. Fine for a patch to their code.


## GRHayL interpolation note (sent by the Author, 19 Dec 2026)
The Author emailed the FUKA maintainer that GRHayL's `find_left_index_uniform_array` (additional_eos_tools 3ffdd51) returns the nearest node instead of the left one, with the effect on the APRLDP crust–core kink (up to 4.3 % in P, 1.8e-3 in Ye at 1.02–1.10e14 g/cm³) and a one-line fix. Awaiting a reply.


## Exchange of 19 Dec 2026 (the Author)
The maintainer asked about the use case; the Author replied that Roemer is built with an AI assistant doing a large share of the analysis and coding under his direction (the maintainer: v3 is mostly AI too). Second reply: horizon finder and quasi-local spin (Study 3's numbers), resolutions run so far (M/32–M/48), speed (13 ns/point on the 4090, ~5 on an H100), the roadmap, the Author's background. **Promise:** once multi-GPU support works, run isolated and binary black holes at ~0.004 M and send the performance measurements (January 2027).
