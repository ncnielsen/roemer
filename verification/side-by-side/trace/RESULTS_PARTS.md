# Naming parts: the proof on our own plants

## First version (a8c8b5bc), 25 December 2026: **not passed, 34 of 36**

Sealed draws, run once. Criteria: [PLAN_PARTS.md](PLAN_PARTS.md). Every case: [parts_first.json](parts_first.json). **No wrong name.** Every "nothing" (4), every single part (10), every setting outside the list (3), the start and the time step were right. Two cases said too little:

| Planted | Answer | Why it is a miss |
|---|---|---|
| coefficient of Γ̃ × 0.8165 and time integration of order 3 | the first, right; nothing of the second, 7.8 % at its strongest | the tool never tried a change of the time integration as a hint, nor said that it could hide: a gap in the tool |
| three parts, two of them small | the large one, right, and one hint, right; nothing of the third | only one hint was given |

As the plan says, this version is not used for the hidden trial.

## Second version (a726591a), 25 December 2026: **passed, 36 of 36**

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
