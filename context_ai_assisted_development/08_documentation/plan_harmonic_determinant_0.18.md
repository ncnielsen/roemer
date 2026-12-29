# Harmonic system: a determinant that is not positive ends the run (C3)

Branch `feat/harmonic-determinant-0.18`, begun on 29 December 2026. Written before any program of this step. The finding: [`rebuild_equations_others.md`](rebuild_equations_others.md), section 7, "A finding for 0.18".

## 1. How it is today

The spatial metric γ_ij is part of the evolved fields. Its determinant must be positive at every point. Where it is not, the equations give numbers that mean nothing:

- *Zero:* 1/det is infinite, and the numbers of the next step are not finite.
- *Negative, with a positive lapse²:* every number can stay finite. In the damped-wave gauge the logarithm does not read the sign, and in the other gauges there is no logarithm at all. Nothing ends the run for certain.

The run loop already looks at the state. On the processor it does so at every step. On a card it does so whenever the state has been copied back: at the first and last step, when an observer is due, and before a checkpoint.
It asks only whether every number is finite.

## 2. Where the check can stand

| | In the kernel, at every stage | Where the state is looked at |
|---|---|---|
| Covers | with the check in the logarithm: the damped-wave gauge only. Every gauge needs a branch or a flag of its own | every gauge: it reads the metric, not the gauge |
| Finds it | at the stage where it happens | at the next look; a card can take many steps before that |
| Changes | the kernel by hand, the printed text, the processor's list, and through `gh.cu` also the programs of scalar Gauss–Bonnet | no kernel and no list |
| Costs on a card | a comparison at every point and stage, and a flag to be read back at every step | nothing on the card; 14 operations at a point on the processor, at a look |
| Needs | measuring again on both cards | nothing on a card |

**Chosen: where the state is looked at.** It is the only one of the two that covers every gauge in one place. It is the same code on both devices, because the look is always at the processor's copy. No program of a card changes.

## 3. What is built

1. *The check:* det γ > 0 at every evolved point of every box, with the determinant calculated by the operations of the equations (`gh::equations::split`), so that its sign is the one they use. Excised points do not count: no evolved point reads them, and the values extrapolated into the hole may have any determinant.
2. *The end:* an error of the kind `Numerics`, which the output's `result` holds too. It names the time of the look, the level (from 1, the coarsest, as in run files), the box if the level has several, the position, the value, and how many points of that box are concerned.
   The finest level is named first, since a coarser one gets its values from it.
3. *Checkpoints:* such a state is not written, so the last good checkpoint stays, as for a state that is not finite.
4. *Order:* numbers that are not finite are reported first, as today. Around such points a determinant of any sign is a consequence and not a cause.

The run loop gets one question more, `System::refused_state`: a finite state that the run may not go on from. Its usual answer is none, so no other system changes.

## 4. The cost

Nine multiplications and five additions at a point. One step has four stages of at least 5,088 operations each at a point, so the check is about 0.07 % of the operations of a step. On a card it runs only at a look, for which 24 numbers a point are copied anyway.

## 5. What it does not do

- On a card the time in the message is that of the look, not of the first bad step. More frequent observers narrow it down.
- A determinant that becomes negative and positive again between two looks is not seen. A state between two stages of one step is not seen either.
- A state that has become non-finite by the time of the look ends with today's message, which names the time only.
- Programs that step a `GhTree` themselves, without a run file, are not checked.
- Scalar Gauss–Bonnet gravity has the same metric on the same boxes, but it is another system and stays as it is here. It could answer the same question with one function.

## 6. Criteria, set before the program

| | Criterion |
|---|---|
| H1 | A state with a negative determinant at one point ends the run with an error that names level, position and time; so does one with a determinant of zero. On the processor and on the emulated card, on a refined level |
| H2 | A metric with a negative determinant everywhere, on which every number stays finite, ends the run in the gauges without damped wave, with its shift part, and with its logarithm. Before this step it runs to the end |
| H3 | Such a state is not written to a checkpoint |
| H4 | A determinant that is not positive at an excised point does not end the run |
| H5 | Healthy runs keep every bit: the harmonic run files of `begin_runs`, straight, stopped and resumed, before and after this step: 0 differences in rows, attributes, checkpoints and log. The existing tests of harmonic run files pass on both devices |
| H6 | The check takes at most 1 % of the time of a step on the processor |
| H7 | The programs for NVIDIA and AMD cards are the same, character for character, for every system, the harmonic one included (`compare_card_programs.py`) |
| H8 | The recorded stable interface does not change |

## 7. Results, 29 December 2026

| | Result | |
|---|---|---|
| H1 | One point of level 2 with −0.25 or 0: `t = 0.4: the determinant of the spatial metric is -2.5e-1 at (2, 0, -1.8) on level 2. …` on the processor; on the emulated card at 0.2, the first look after the step | **met** |
| H2 | The metric diag(−1, −1, 1, 1): eight steps without the check end with every number finite in each of the three gauges; with it the run ends with the error, on the processor's stand-in for a card and on the emulated card | **met** |
| H3 | A checkpoint before every step: the one on disk is that of the step before | **met** |
| H4 | An excised point with a negative determinant: the run completes | **met** |
| H5 | `begin_runs`, both harmonic run files, 21 runs with 71,412,580 numbers: 0 differences. The run files on the processor and on the emulated card give the same bits, stopped and resumed too | **met** |
| H6 | 33.5 ms of 42,959 ms at 65³ on two levels, medians of 7: 0.078 %. The computer was heavily loaded (load about 20) | **met** |
| H7 | 123 programs for NVIDIA and 123 for AMD cards, and the compiler settings: the same | **met** |
| H8 | `inventory.py --check --rust`: as recorded, 1,973 lines of Rust | **met** |

Not run: anything on a real card. The check does not run there, and no program of a card changed.
