# 0.17: the rebuild

Decision D118 (26 December 2026). **Accepted by the Author** (2026-12-26 07:49, D119). All steps approved in advance on 26 December (D133); begun the same evening (D132). Step 0 runs beside 0.16; the others start when 0.16 is out. The IDs are those of the review of 25 December
(branch `review/rewrite-2026-12-25`, folder `REVIEW_2026-12-25_rewrite`: 01_questions.md, 03_architecture.md, 07_migration.md).

## The aim

Each equation is written once, the time step is written once, and every kind of hardware runs the same list of operations. The physics stays; the structure around it is exchanged piece by piece. It is not a new start from an empty folder.

## Rules

1. A step changes the structure or a result, never both. Structure steps keep every value to the last bit, on the processor and on real cards.
2. What is replaced is removed in the same step. No two versions stay side by side.
3. Speed on a real card is measured before and after. A generated kernel that is slower than the present one does not replace it.
4. Every step is useful alone, so the work can stop after any of them.
5. The breaking changes of the run file come together, so that files are converted once. This is no promise that later versions break nothing.

## Steps

| | IDs | What | Needs a real card |
|---|---|---|---|
| 0. The net | RW-1, RW-2, RW-3 | Right answers from independent programs for every system of equations; the emulated card in the automatic checks; short tests with default settings | no |
| 1. Run files and checkpoints (breaking) | RW-10, RW-8, first step of RW-13 | Format 4 from one table of keys; one start, resume and branch; one description of the saved state; a report of the masses asked for and obtained | no |
| 2. Trial of the two ideas | RW-5a, RW-6a | The main equations (Z4c, CCZ4, BSSN) written once, on the processor; the time step as a list, on the processor | no |
| 3. **The deciding point** | RW-5b, RW-6b | The same on one card. If the speed on the RTX 4090 and the RX 9070 XT is not at least that of today, stop here, keep today's kernels and say so | yes |
| 4. Several cards | RW-6c, RW-7 | Several cards and two computers run the same list; positions as whole numbers | yes |
| 5. Matter | RW-6d, RW-5c, RW-14 | Fluids, magnetic fields, neutrinos, the other systems; less memory on the card | yes |
| 6. Outside | RW-9, RW-12, RW-11 | Observers, extensions that work in blocks and on the card (breaking), layers inside `roemer-core` with a test of their directions (D137) | yes |
| 7. Names | D141, D142 | `roemer_core::` and `roemer_gpu::` in Rust code, the Python packages in the `roemer` family of names (both breaking), last, when every other branch is merged | yes |

RW-15 (the edge of a refined box, filled once per step of its parent) stands alone and can come at any time. RW-20 to RW-27 change results and are not part of the rebuild; each has its own decision. RW-20 (D125) moved to 0.18 (D140): it needs a comparison with GR-Athena++ first. The neutrinos' blocking by both nucleons (D127) comes in the same step.

## Open

- An estimate of the time per step, after step 0 and the trial of step 2.
- What of steps 5 and 6 must be in 0.17 and what may follow in 0.18.
