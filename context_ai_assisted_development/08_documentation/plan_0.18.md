# 0.18: neutron stars and cosmology on two computers

Begun 28 December 2026, 23:27, by the Author's word. Collects what earlier decisions gave to 0.18 (D106, D107, D125, D140, D143, D149); it decides nothing new. **The mergers (B3, B4) moved to 0.19 on 28 December, 23:39 (D155);** 0.18 is not held for them.

## Rules

1. Failed checks and faults come before new features (D70, D71). A failed physics result is first run in another code, on two spacings (D121).
2. Criteria are committed before the runs they judge. A miss stays on record.
3. Structure and results are never changed in the same step. New stored reference values need the Author's yes.
4. Who has read another code's part does not write ours (D101).
5. Moving excision joins only if its research succeeds in time; 0.18 does not wait for it.
6. The release runs every test (D154 is for small releases).

## Work

| | What | Needs | Waits for |
|---|---|---|---|
| A1 | Cosmology on two computers in one run | emulation, then two computers | nothing |
| A2 | Neutron stars on two computers, with magnetic fields and neutrinos | emulation, then two computers | A1 |
| A3 | The uneven work inside a star shared by the measured cost of matter; first an answer to the cost test that 0.17 missed (D153) | the RTX 4090 | the card |
| B1 | The metric that the fluid feels, from the grid points (D125, D140). **The comparison that D125 asked for is done** (26 December, branch `verify/side-by-side-0.16`, side-by-side/star-two-levels/PLAN.md, sections 7 to 10): GR-Athena++'s drift does not fall between the finest grids either, so it does not count against the new way; the rise in ours came from the outer edge. Next, by D125: the code, on the processor and on cards, off unless a run file asks for it | laptop, then the card | C1 on the laptop |
| B2 | The leakage's diffusion formula: both versions on more stars (D149) | iconia's processor | the Toolkit run, about the evening of 29 December |
| B3 (0.19) | The merger of two neutron stars: another code's result on the problem first, then our series again | B1; the card for days, perhaps rented | B1 |
| B4 (0.19) | The three magnetised mergers | rented cards, price first | B3 |
| C1 | The list of 37 known uses of an upper layer made shorter (D143) | laptop | nothing |
| C2 | A command that compares the card programs of two commits (D154), before 0.17.1 | laptop | nothing |
| B5 | The outer edge: with the edge at 21 to 22 neither of our two conditions holds a star at rest (−0.85 % with the default one at spacing 0.5, −0.30 % with the edge at 44). Written by someone who has not read the other codes' edge | a third reader of the note, a writer | the trumpet and the orbiting pair with both conditions, before any default changes |
| C3 | Less memory on the card (further steps of plan_card_memory_0.17.md); harmonic equations: the determinant that is not positive gives an error | laptop, then the card | A1, C1 |
| C4 | From the website review: graphics-card tests that still allow small differences ask for equal values (WV-13); every passed comparison with a paper leaves an automated test (WV-33) | laptop, then both cards | nothing |
| C5 | The Z4c kernel on the H100: 0.17.1 takes 11 % longer than 0.16.1 for a right-hand side on one and the same card (5.3 against 4.8 ns per point; benchmarks/results/gpu_devices/survey_0.17.1_20261229), while the RTX 4090 became faster. Find which part of the printed kernel costs the time, and keep the faster form for each kind of card, with equal values | laptop for the kernel's text; a rented H100 for the measurements, price first | nothing |

A1, C1 and C2 begin now. The order on the RTX 4090: the FUKA hole at 0.006 M, the postponed measurements of 0.17, A3.

## State, 29 December, 01:20

Written: C1 (33 of 37 lines gone; the four in `mesh` stay), C2, A1 in emulation. Their suite runs on the joint branch `try/step1-0.18`. Being written: A2, B1. Begun at 02:48: C3 (the determinant that is not positive, and a plan for less card memory) and the specification for B5, by a reader who does not write the code. The specification is written (spec_outer_edge_0.18.md); its step L, the noise in the linear model, comes first and can stop the work. The control beside it, today's edge with the power 3 instead of 1, runs in the same comparisons; if it does as well, the smaller change is taken. **Step L is judged (29 December, 04:20): both forms of the new condition miss it.** One is unstable; the other stays small but its noise still grows at 100 crossing times (1.44 and 1.43 between the last two quarters, 1.2 allowed). It ends here, without any code in the solver (section 10 of the specification, branch feat/outer-edge-0.18). The control is now the only candidate; it has to meet the same step first. C3's check of the determinant is written (04:35, all eight criteria met) and joined into try/step3-0.18; the card-memory steps A, B and C of plan_card_memory_0.18.md are being written, D waits for B1. C4 begun.

**29 December, 15:50.** `integration/0.18` is 3a77c237: A1, A2, B1's code, B5's code, C1, C3 and the published comparisons of C4 (full tests of 69bc8249: 1392 passed on the processor and 485 in emulation; one expected text of a memory prediction corrected). A2's long comparison, the whole matrix of stars on two computers against one card in emulation, passed (2866 s). B5: the hole at rest meets H1 and H2, the star misses S4; the orbiting pair is being judged. `try/step5-0.18` adds 0.17.1; its full tests run since 15:48.

**29 December, 18:55, A3.** Written on `feat/uneven-work-0.18` (0a53bfbf) and not merged. By the planner's count the busiest of three cards gets 5.9 to 7.3 % less work for one star with M1 neutrinos; with two or four cards, and without M1, nothing changes, and with two stars at most 1.6 %. One criterion (U-d, the rounds of emulated cards) was missed: 4.9 % less, 5 % asked. Decided by D157: the branch waits for `cost_of_matter` on a quiet RTX 4090 (criteria F7 and U-f). If the measured cost does not bear out the gain, the mechanism stays out of 0.18. The criterion is not changed.

**29 December, B6, what `roemer check` can see coming.** Agreed by the Author. The keys of a run file are checked from one table; the warnings about physics were added one at a time. B6 makes a list of our failed runs and recorded limits, and says for each whether `check` warns, refuses, could warn (from which keys, by which measured number), or cannot know. New warnings follow only where a run or a paper gives the number, each with a test that it comes and one that it stays away. The draft for CCZ4 with a black hole (`feat/ccz4-warning-0.18`) is the first and waits for the runs R3d and T3.

**29 December, 21:35, B2 and B6 are done.** B6: five new warnings, joined on `try/step6-0.18`; its full tests come tonight. **B2** (`verification/neutrino-leakage-formula/`): beside transport on eight new stars, at zero spacing, Ruffert et al.'s diffusion time is nearer than ours by the rule fixed beforehand, but still a factor of 2 to 3 off, worse for ν_x, and on cells of 0.075 to 0.3 the rule says undecided. A factor of about 20 in our own formula came as near, seen afterwards and so not a test. **Decided by D157:** the usual formula stays in 0.18, because at the spacings that are run no advantage is shown; no second formula is added; the guide tells how far a leakage is from transport. Open for the Author after 0.18: whether to test the factor 20 on fresh stars.

**Before the release:** a review of the website and the guide against the release candidate, by a reader who did not write them (D156).

## Open, for the Author when it is their turn

- C1: decided 29 December (D157): boxes of `mesh` that hold any kind of grid (`RefinedTree<G>`) come as the first step of 0.19, not in 0.18. The change names about 81 files, the same that A2, B1 and B5 are written in now; it is Breaking for two stable paths, so it is done before 1.0. A small trait in `mesh`, what only Z4c needs moves to `spacetime`.
- B1: whether the new way becomes the usual one. To be asked with the numbers still missing: the speed on a card, magnetic fields, and a star falling into a hole (near a puncture the new way's volume element is worse by 30 to 57 per cent).
- B3 and B4: which runs, and what a rental may cost.
- The test of A1 and A2 on two real computers: the second one of 0.15 is given back.
