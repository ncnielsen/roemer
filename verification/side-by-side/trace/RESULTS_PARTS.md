# Naming parts: the proof on our own plants

## First version (f916af4b), 25 December 2026: **not passed, 34 of 36**

Sealed draws, run once. Criteria: [PLAN_PARTS.md](PLAN_PARTS.md). Every case: [parts_first.json](parts_first.json). **No wrong name.** Every "nothing" (4), every single part (10), every setting outside the list (3), the start and the time step were right. Two cases said too little:

| Planted | Answer | Why it is a miss |
|---|---|---|
| coefficient of Γ̃ × 0.8165 and time integration of order 3 | the first, right; nothing of the second, 7.8 % at its strongest | the tool never tried a change of the time integration as a hint, nor said that it could hide: a gap in the tool |
| three parts, two of them small | the large one, right, and one hint, right; nothing of the third | only one hint was given |

As the plan says, this version is not used for the hidden trial.

## Second version (14544fce), 25 December 2026: **passed, 36 of 36**

New sealed draws, run once. Every case: [parts_second.json](parts_second.json). SHA-256 of the draws `73f318bc371a9861ea089294f1b0fafd57f74000bd6eba1fefa6a50d684900a5`, of the answers `4cb8e79e2ef10c82e153878f38c25e48f081abb8c5222969962691eb5958542f`.

| Planted | Met | |
|---|---|---|
| nothing | 4 of 4 | |
| one setting | 10 of 10 | number right to 4 × 10⁻⁴ of itself |
| two settings | 14 of 14 | **both named in 8**; one named and the other rightly hinted at in 4; one named and the other only said to be able to hide in 2 (dissipation under a change 10⁴ times stronger) |
| three settings | 3 of 3 | one not decided; in two, the third (dissipation) only said to be able to hide |
| outside the list | 3 of 3 | not decided |
| time step, start | 2 of 2 | |

**What it does not show**
- The "other code" was Roemer made different. On the real one only one setting has been tried, dissipation, and its value was known by then.
- **Two settings of very different strength:** the weaker one is not named. Of 14 pairs, 6 were met only in this milder way, which the criteria allow.
- Outside the list, three terms of the equations were tried. A setting that no one thought of could still look like a pair.
- Another order of differences cannot be named (RULE.md).

## The second hidden trial, in the other code, 25 December 2026: **missed**

The setting was drawn by a computer (nothing, one, two, or one outside the list) and sealed; the one who planted it had not looked either. The tool's answer (d13feca2, [answer_hidden2.txt](answer_hidden2.txt)) was committed at 00:58, the seal opened after 01:00.

| Planted | Answer | By PLAN_PARTS.md, part 2 |
|---|---|---|
| **one setting: time integration of order 3 in place of 4** (`MoL::ODE_Method = "RK3"`, 3 steps) | **not decided**; nearest `rk3`, which leaves 31.9 % (5 % allowed) | in the list, so "not decided" is a **miss** |

**No wrong name was given,** and the nearest was the right one: every other single setting leaves 98 % or more. That does not make it a pass.

**A likely reason, not tested when this was written; it was the reason ([RESULTS_FORMS.md](RESULTS_FORMS.md), part 0):** "order 3" is not one method. All three-stage methods of third order do the same to a linear equation, but differ in the nonlinear terms at the size of their own error, and that error is just what is compared here. If the other code's method is another one than ours, ours cannot give the difference to 5 %. The dissipation's 0.0102 was named because there both codes do the same thing.
What the rule lacks, then, is that a *kind* of setting may have several forms. Whether to try several methods of order 3, or to answer "time integration, another form than ours", is for a new rule, written before a new hidden setting.

## The third hidden trial, in the other code, 25 December 2026: **met**

The tool frozen in cb09a5aa, run once. Its answer ([answer_hidden3.txt](answer_hidden3.txt)) was committed at 02:28 (49f04b54); the seal was opened at 02:30. The kind and the settings were drawn by a computer, and the one who planted them had not looked.

| Planted: two settings | Answer | By PLAN_PARTS.md and PLAN_FORMS.md, part 2 |
|---|---|---|
| no advection of the lapse (`ML_BSSN::advectLapse` 1 → 0, a change of −1) | advection of the lapse, change **−1.003** | right, 0.3 % off (10 % allowed) |
| time integration of order 2 in place of 4 (`MoL::ODE_Method = "RK2"`, 2 steps) | **order 2**; nearest form Heun | right; beside another setting the order is enough |

With both, 1.5 % of the difference is left. No wrong name.

**For the record**
- A first draw was thrown away before anyone saw its fields: order 6 of the differences made the other code stop. It was replaced by a new draw, after each choice had been tried by itself. Order 6 could therefore not be drawn any more.
- The toolkit's `RK3` could not be drawn, because the tool had learnt its form from the second trial.
- Three hidden trials in all: the first (dissipation) was opened before this tool existed, the second was missed, the third is met. One trial met shows that the tool *can* name two parts in the other code, not how often it will.
