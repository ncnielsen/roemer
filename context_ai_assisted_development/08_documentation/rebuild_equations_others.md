# The equations written once: the other systems (RW-5c)

Part of step 5 of [`plan_rebuild_0.17.md`](plan_rebuild_0.17.md), branch `rebuild/equations-others-0.17`, planned on 27 December 2026. It goes on from [`rebuild_equations_once.md`](rebuild_equations_once.md) (processor) and [`rebuild_equations_card.md`](rebuild_equations_card.md) (card). Sections 1 to 4 were written before any program and any measurement of it.

## 1. What is there twice today

Operations: instructions in double precision at a point in the machine code for an RX 9070 XT (hipRTC of ROCm 10.2), from the kernels as they are.

| Part | Card, by hand | Operations | What stands in the way of one list |
|---|---|---|---|
| Weyl scalars with the Ricci tensor, physical K_ij (`z4c.cu`, `psi4.rs`) | about 230 lines | 2,042 | nothing. The Ricci tensor is already written once for the processor |
| What a matter model is given (`matter_at_point`), and the models Maxwell, Maxwell with cleaning, scalar, complex scalar, Proca | about 40 lines and the models | about 2,000 with Maxwell, beside some 5,300 of the spacetime | nothing in these models. A model of the user's own is a function we do not see |
| Generalized harmonic (`gh.cu`, `gh/equations.rs`) | 170 lines at a point | 3,245 | the stencils depend on the point (excision, edges); a logarithm made of bit operations |
| Scalar Gauss–Bonnet (`sgb.cu`, `sgb/equations.rs`) | 320 lines | 7,825, and 4,794 instructions that move numbers through memory | an 11 × 11 system solved with pivots, that is with branches on values |
| Radiation fluid of cosmology (`cosmology.cu`, `cosmology/fluid.rs`) | 200 lines | 4,642 | fallbacks on values at the faces; its files are close to those that the order of steps for matter changes |
| Outer boundary (`z4c.cu`, `boundary.rs`) | about 90 lines | about 530 | stencils that depend on the point; the same few operations for each field, so nothing occurs twice |

## 2. The order, by gain against risk

1. **Weyl scalars, the Ricci tensor, K_ij.** `weyl_eb` over the number type `Real`; one list from the fields to E_ij and B_ij, on the processor and printed for the card. *Gain:* `ricci_conformal`, `weyl_eb` and their differences go from `z4c.cu`; the program that every run compiles gets shorter. A step is not faster, since the scalars are computed only for waves and output. *Risk:* small. It is also the first list with outputs that are no rates.
2. **What matter is given, and the five field models.** The models over `Real`, recorded in the same list as the spacetime, so that both share the metric and its derivatives. *Gain:* the largest: on the processor matter is the one part still called point by point (3,876 ns with Maxwell against 2,577 without); on the card the part by hand is over a quarter of the operations. *Risk:* medium: `Matter` and `GpuMatter` are open to users. They stay as they are; a model may say in addition that it can be recorded, and one that does not is called as today.
3. **Generalized harmonic.** The list begins at the differences: ψ, Q, H and their 132 derivatives are its inputs, and the stencils stay where they are, on both devices. The logarithm becomes an operation of the list that calls today's function on each device. *Gain:* the processor, by hand and point by point today, should gain most; the card some, because the sums over symmetric pairs repeat. *Risk:* medium.
4. **Scalar Gauss–Bonnet up to its linear system.** The matrix and the source as one list; the solver with pivots stays by hand on both devices. *Risk:* large: sums over four indices make a long text, and the compilers' time grows faster than its length. So the list is recorded and counted **first**, on the processor only (rule S3).
5. **Radiation fluid.** Not before the order of steps for matter is merged. Nearly no operation occurs twice there, so no gain in speed is expected, only one text instead of two.
6. **The outer boundary stays by hand** (decided on 27 December). No operation occurs twice, its cost is small, and its stencils would need a list for every kind of point. Its two texts are compared bit for bit in the tests.

The linear code (`linear.cu`, about 150 lines at a point) is not in the task. It would be easy after 1, and few runs use it.

Each of 1 to 5 is a commit or more of its own that can be merged alone. The order of steps, the hosts' stepping and `fluid*.cu`, `mhd.cu`, `m1.cu`, `leakage.cu` are not touched.

## 3. Criteria

| | Question | Criterion |
|---|---|---|
| O1 | Same results on the processor? | 0 values differ in any bit between the function before (kept in the test until the comparison is done) and after, on random fields with χ ≤ 0, no shift and numbers of 10^−310 to 10^290, for every option of the system that changes its operations. Two NaN count as the same |
| O2 | Same results on the card? | 0 values differ between the emulated card and the processor for the same cases, with the text for NVIDIA and the one for AMD |
| O3 | The recorded results | no digest changes; nothing recorded anew |
| O4 | Processor's speed (one core, 65³, both versions in turns, medians) | part 2: Z4c with Maxwell at least 1.25 times faster; part 3: at least 1.5 times; parts 1, 4 and 5: not slower (ratio at least 0.95) |
| O5 | Speed on a real card (each of RTX 4090 and RX 9070 XT, 65³ and 129³, median of the times by hand over the median of the new) | parts 2 to 5, a whole step: at least 1.00 at each. Part 1: the Weyl scalars at least 0.90, as they are computed rarely |
| O6 | The wait for the compiler at the start of a run | at most 1.25 times what it is at the start of this branch, for each system, with NVRTC and with hipRTC |
| O7 | The build of the solver | at most 10 % longer |
| O8 | A model of the user's own | the tests with a model that is not recorded pass unchanged on both devices |

## 4. Rules, fixed beforehand

- **S1.** A part that misses O1, O2 or O3 is not merged.
- **S2.** A part that misses O5 or O6 on either kind of card keeps its kernel by hand on both, and the document says so. The processor's half may still be merged, if it meets O4. So the kernel by hand is deleted in a commit of its own, after the measurement.
- **S3.** Scalar Gauss–Bonnet goes to a card only if the counted list has at most as many operations as the kernel by hand and the first compilation meets O6. Otherwise it stops there.
- **S4.** An O4 between 1 and the number named is reported as missed and left to the Author.
- **S5.** Equations and options are not changed, also where a second look finds something: that is reported.
- No other code is read or copied; the sources are our own two texts, which agree bit for bit today.
