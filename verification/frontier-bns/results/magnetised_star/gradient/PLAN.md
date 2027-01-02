# The new outer edge of the magnetic field, on a card and in a binary

Written and committed on 25 December 2026, before any run below had gone beyond its first two units of time.

**Why.** With `a_outer = "extrapolate"`, the default, waves of the gauge that reach the outer edge leave a magnetic field there that grows without a message. `"gradient"` keeps the field outside the blind star at rounding
(`PLAN_blind.md`, amendment 1, on `verify/blind-magnetised-star-0.15`). That was on the processor, one level, one star. Before it can take the place of today's edge (`rule_choosing_methods.md`, point 7) it has to run on a card, on refined levels and in a binary, and its drawbacks have to be known.

**Program:** the release candidate of 0.15 (71238d3d7af9, the one of the blind star), a single RTX 4090. Files in `runs/`, judge `tools/judge_gradient.py`. Each pair differs in `a_outer` alone.

## Runs

| | what | edge at | to t | time, estimated |
|---|---|---|---|---|
| star_one | the blind star of 1.755 M☉, one level, h = 0.25, fixed spacetime: the processor's run again | 8.5, 1.3 star radii | 560 | under half an hour each |
| star_two | the same star on two levels, 0.5 and 0.25 | 14, 2.2 star radii | 560 | under half an hour each |
| binary | the frontier study's binary at 369 m, spacetime evolving, without neutrinos and without its three coarsest levels | **128** instead of 1024 | 1600, before the finest boxes merge | about 2.5 h each |

The binary's edge is brought near on purpose: at 1024 the waves of the gauge arrive late and the false field is minute (`../BINARY_EDGE.md`), so the two edges could hardly be told apart. Here light crosses to the edge twelve times. No number of this binary is compared with the paper.

## Criteria

**Card** (all needed)
1. Both `gradient` runs reach t = 560.
2. Energy outside the star below 10⁻⁶ of E_mag(0) at every output, on one level and on two.
3. The card's E_mag on one level equals the processor's (`processor_h0.25.csv`) to 10⁻⁶ at every output.

If `extrapolate` stays below 10⁻⁶ too, that pair does not show the fault and says nothing about its cure; this is then said beside the result.

**Binary** (all needed)
1. Both runs reach t = 1600.
2. At no output does `gradient` have more energy beyond |x| = 96 than `extrapolate`, or than 10⁻¹² of E_mag(0) if that is more.
3. The new edge changes nothing inside: E_mag within 10⁻⁴, B_max 10⁻³, rest mass 10⁻⁶ and largest density 10⁻⁴ between the two runs, at every output until `extrapolate` has more than 10⁻⁶ at the edge.

The energy is ½ Σ b² √γ h³ from the stored volumes (W taken as 1), every 20 for the stars and every 80 for the binary.

## Predictions

- One level: `extrapolate` about 1.5·10⁻² at t = 560, as on the processor; `gradient` below 10⁻¹³. Card and processor within 10⁻⁸.
- Two levels: `extrapolate` grows, but later and less; `gradient` below 10⁻¹².
- Binary: `extrapolate` leaves a field beyond 96, far below 10⁻⁶; `gradient` at least a thousand times less. Inside the two agree to 10⁻⁶.

## Known already

The processor's runs of the blind star with both edges. Of the files here, only a trial of two units of time on the processor (all four stars; the binary for one unit), to test the files and the judge: no field had reached an edge.

## Stopping rules

Each run once; none is repeated with other settings. A run ended from outside goes on from its checkpoint. A run that stops with an error or a value that is not finite fails its part. No criterion is moved. If one is missed, the cause is looked for before the edge is proposed as the default.

A pass does not cover: matter flowing out through the edge, a merger, several cards, neutrinos.

---

# Results, 26 December 2026

Six runs on the RTX 4090, each once, each to its end. Judged by `tools/judge_gradient.py` as committed; its words are in [`results/card.txt`](results/card.txt) and [`results/binary.txt`](results/binary.txt).

| Part | Verdict |
|---|---|
| **Card** | **met**, all three criteria. But on two levels today's edge does not show the fault either (at most 2.2·10⁻⁹), so that pair says nothing about its cure |
| **Binary** | **missed**: 1 and 2 are met, **3 is missed** in all four quantities |

![The field outside the star; the difference of the binaries](results/gradient_edge.png)

**Card.** On one level today's edge leaves a field outside the star that reaches **0.59 of the star's own magnetic energy** by t = 560; the new edge leaves 1.4·10⁻¹⁶. Card and processor agree in E_mag to 9·10⁻¹¹.
**Binary.** The new edge leaves nothing beyond 96, today's 7·10⁻¹³ of the energy. Inside, the two runs differ by more than allowed:

| | largest difference | allowed |
|---|---|---|
| E_mag | 2.2·10⁻³ | 10⁻⁴ |
| B_max | 4.6·10⁻³ | 10⁻³ |
| rest mass | 9.3·10⁻⁶ | 10⁻⁶ |
| largest density | 1.8·10⁻⁴ | 10⁻⁴ |

**When they part** (read afterwards). Up to t = 200 the four quantities are the same to the last bit. At t = 208, when the first trace of the edge arrives, E_mag and B_max differ in the last digit (10⁻¹⁵); at 240 by 10⁻¹⁰, at 320 by 10⁻⁶, near 1000 by 10⁻⁴ and at the end by some 10⁻³. The field beyond 96 then holds less than 10⁻²⁰ of the energy (t = 240).
So a difference in the last digit grows by twelve powers of ten. Whether *any* last-digit difference grows like that in this binary, or only one that the edge makes, **is not known**: there is no pair of runs with the same edge to compare with. The plan should have had one, as its third criterion cannot be read without it.

**Predictions.** Right: `gradient` on one level, card against processor, `extrapolate` on two levels being later and less, the field beyond 96. Wrong: `extrapolate` on one level (0.59 instead of 1.5·10⁻²); `gradient` on two levels (2.0·10⁻⁹ instead of below 10⁻¹², the same as today's edge there, so it does not come from the edge condition); the binary inside (10⁻³ instead of 10⁻⁶).

**What follows.** By the stopping rule the new edge is **not proposed as the default** now. It stays an option, and for a star near the edge on one level it is the right one. What would settle it: the binary with today's edge once more, its start changed in the last digit (3 hours on the card), with the rule fixed before: the edges' difference counts as harmless if it is at most three times that pair's. The plan of it is not made here; it needs a word from the Author.

## The control, written before its run, 26 December 2026

A miss, by this plan, asks for its cause before the edge is proposed. The question is whether the four numbers above say anything about the edge, or only how far any two runs of this binary part that differ by next to nothing.
**One run more:** `runs/binary_control.toml`, the same as `binary_extrapolate` with the field's first energy larger by 10⁻¹⁰ of itself; the same program, card and length. For each of the four quantities, *spread* is the largest relative difference between it and `binary_extrapolate`, taken as in criterion 3.

**Counted from the same age** (changed before the run, 26 December 2026, 13:52; nothing of it had been seen). The two edges' runs are the same until t = 200 and differ in E_mag by 10⁻¹⁰ at t = 240; the control differs by 10⁻¹⁰ from t = 0 and would have 240 units of time more to grow, which makes a pass too easy. So the spread is taken over the control's outputs up to **t = 1360** only, and the edges' difference over theirs up to 1600: both 1360 after the difference in E_mag was 10⁻¹⁰. The values of the control up to 1600 are given beside it and judge nothing.

- If `gradient`'s difference is at most **twice** the spread in all four, criterion 3 asked for more than two runs of this binary can give: the edge changes nothing inside beyond that, and it may be proposed to the Author with the miss told beside it.
- If it is more in any of the four, the miss stands and the edge is not proposed.
- If the control does not reach t = 1600, nothing is concluded.

The first verdict (failed) stays on record either way. Prediction: the spread lies within a factor of 3 of the four numbers.

# Result of the control, 26 December 2026

The control ran once, to t = 1600. Judged by the rule above with `tools/judge_control.py`; its words are in [`results/control.txt`](results/control.txt).

| | the two edges differ by (to t = 1600) | spread (to t = 1360) | ratio (at most 2) | |
|---|---|---|---|---|
| E_mag | 2.20·10⁻³ | 1.11·10⁻³ | 1.98 | met |
| B_max | 4.65·10⁻³ | 8.43·10⁻⁴ | 5.51 | **missed** |
| rest mass | 9.26·10⁻⁶ | 4.53·10⁻⁶ | 2.04 | **missed** |
| largest density | 1.83·10⁻⁴ | 4.38·10⁻⁴ | 0.42 | met |

**The control failed: the miss stands, and the new edge is not proposed.** It stays an option.

The control also answers the question that was open: a difference of 10⁻¹⁰ in the field does grow in this binary, to 10⁻³ in E_mag. So a good part of the difference between the edges is no more than that. For the largest field strength it is not enough: there the edges differ by 5.5 times the spread (by 3.0 times, if the control is counted to t = 1600 as well, which judges nothing).
The prediction (the spread within a factor of 3 of the four numbers) was right for three quantities and wrong for B_max.

---

# The edge twice as far away, written before its runs, 2 January 2027, 13:16

**The question.** With the edge at 128 the two edges gave different values inside, and it is not known which is right. The same binary is run with the edge at 256, once with each edge: `runs/far_gradient.toml` and `runs/far_extrapolate.toml`. One coarser level is added; the boxes inside, the program (the release candidate of 0.15), the card's kind and the length are the same. About three hours each on the own RTX 4090. The Author allowed it on 2 January 2027.

**What limits the answer, said beforehand.**
- The edge at 256 is an edge too: light needs about 480 to go there from a star and come back. After that the far runs carry a trace of their own edge. So both are run.
- A difference of 10⁻¹⁰ grows to 10⁻³ in this binary (the control above). So two runs that differ in anything at all part by about that much.
- The edge of the spacetime moves as well. A far run differs from a near one by this too, and it may be more than what the two magnetic edges make.

**A. Do the two edges agree when they are far away?** Counted from the same age, as in the control: from the first output at which E_mag differs by 10⁻¹⁰. The difference of the far pair up to t = 1600 may be at most **twice** the control's spread at the same age, in all four quantities. Met: with the edge at 256 it does not matter inside which one is taken, and what the near pair missed came from its near edge. Missed in any: the two edges act differently inside even from there.

**B. Which near edge is right?** The one that is nearer to the far runs: its largest difference from them, to t = 1600, is at most **half** of the other's, in E_mag and in B_max, against both far runs. All four comparisons must name the same one. Otherwise it is **not decided**, and by then the binary can not decide it.

**What follows.** The default changes only by the Author's word, whatever comes out. With "gradient" in B and A met, it is proposed. With "not decided" the next step is a problem whose answer is known, not one more run of this binary.

**A second run in the generalized harmonic formulation (D166)?** No: the edge is the vector potential's.
**Stopping:** each run once, with a saved state. One that stops with an error or a value that is not finite: nothing is concluded. `tools/judge_far.py` judges; fed with the near pair in place of the far one it gives the control's own numbers.
**Prediction:** A met 60 %. B: not decided 75 %, gradient 20 %, extrapolate 5 %.
