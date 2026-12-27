# The equations written once: the same text on one card (RW-5b)

27 December 2026. Branch `rebuild/equations-card-0.17`. This is the deciding point of `plan_rebuild_0.17.md` (step 3). RW-5a wrote the vacuum equations once and records their operations for the processor (`rebuild_equations_once.md`); here the record is printed as the source of a kernel for CUDA, HIP and the emulated card. This page is committed before the program.

## What is built

1. **The printed function.** From the record of `z4c_rates::interior` for a set of options: a device function with the signature of `z4c_rhs_point`, vacuum only. The options that decide the operations (formulation, lapse, shift, damping divided by the lapse, form of the dissipation and its weight, Γ̃ in the Ricci tensor) are fixed in the text; the numbers (h, σ, κ₁, κ₂, η, floor of χ, shift weight) stay arguments. Every kernel around it (right-hand side, fused stages of the step, boundary) is today's text, so only this function differs between old and new.
2. **The switch.** A constructor hidden from the documentation, for the measurement and the tests. No run file, no option and no environment variable reaches it. Today's function stays what every run uses.
3. **The order of the text.** The operations, their operands and their order inside a sum are fixed by the bits. Free is when a value is computed or loaded, and whether it is computed or loaded again. The printer uses that to keep few values alive at a time, because a card has 255 registers of 32 bits for a thread (127 numbers) and what does not fit goes to memory. More than one order may be measured.
4. **The comparison on the emulated card**, over the options of RW-5a that apply to vacuum.
5. **The measuring program** `gpu/examples/equations_speed.rs`: old and new alternating on the card at 65³, 129³ and 193³, right-hand side and whole steps, a table, and the bits compared there.

## Criteria, set before the program

| | Criterion |
|---|---|
| B1 | Emulated card: for every set of options in the test, 0 values of the new right-hand side and of the state after whole steps differ from today's kernel. Two NaN count as the same, whatever their sign. |
| B2 | Each real card (RTX 4090, RX 9070 XT): the measuring program finds 0 differing values at each size. |
| B3 | Each real card: whole steps with the new kernel are at least as fast as with today's at 65³, 129³ and 193³: (median time old)/(median time new), rounded to two decimals, is at least 1.00 at each. The right-hand side alone is reported and does not decide. |
| B4 | One order of the text meets B3 on a card in the same run of the program at all three sizes. The two cards may use different orders of the same operations. |
| B5 | The program ends within two minutes on a card, compilation included. |

B1 to B3 together decide. If B3 fails on either card for every order, today's kernels stay, as rule 3 says.

Reported and not deciding: the time to compile, the registers and the memory for values that did not fit, where the compiler tells them.

## Not in this piece

Matter, the kernels of several cards, refined boxes, removal of today's kernel.
