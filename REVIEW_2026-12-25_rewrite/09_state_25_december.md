# 9. The project on 25 December 2026, and what this review adds to it

**Nothing here is approved.** Ask the Author before you act on anything (rule zero, `00_START_HERE.md`).

While this review was being written, the project published 0.15.0 and `main` received 282 more commits on the way to 0.16. This page says where
the two meet, so that nothing is done twice. The state is that of `main` at `fff906fa` (25 December, 23:39). It ages quickly: read
`context_ai_assisted_development/08_documentation/coordination.md` for today's.

## 9.1 The public history was replaced

- `v0.15.0` is commit `a61ef22d`. Its program code (`.rs`, `.cu`, `.py`, `.toml`, `.yml`) is the same in every byte as the code that was reviewed, except for the
  recorded values in `benchmarks/regression/reference.toml`. So every finding holds for the release.
- The review was made on two commits of the **old** history, `da0f3d72` (release branch) and `76ca74af` (`main`). They no longer exist in the public
  repository. The same commits there are `343083a0` and `517c66a6`. This folder names commits of the public history.
- **This folder was first written into a checkout of the old history. Put it into a fresh clone. A branch pushed from the old checkout would
  bring the old history back.**

## 9.2 Three failed checks of 24 and 25 December: their causes

The project keeps a missed check as missed, and says of each what is not known. For these three the cause can be shown from the numbers that the project itself
stored. Nothing of this changes a verdict.

| Check | What was open | What this review found | How sure |
|---|---|---|---|
| **8.** Gauge wave, 1,000 crossings, harmonic system | whether the growth is the mode of Babiuc et al.; no order could be read | it is that mode: a factor common to the whole wave, log = 859 A² h⁴ t², order 4.00 between every pair of spacings (GSC-15) | shown from the stored norms of all six runs |
| **9.** Scalar field of a hole at weak coupling | why the field on the horizon is 0.4 % low without spin | the zone where the coupling is switched off ends one grid cell inside the horizon; with it in the model the project's curve is met to 0.04 % at all times (GSC-14). With spin 0.5 it explains only a quarter of the miss | a separate program in one dimension, not confirmed by a run in three dimensions |
| **6.** A moving boson star: 6.1 % too slow on all three grids | whether the coordinates still move, or a shift term of the field is wrong | the coordinates: the speed that the gauge must give was calculated without a free parameter and is 6.10 % too low; the runs measured 6.11 to 6.18 % (9.3) | calculated, and supported by two short runs |

## 9.3 Why a moving star is slow in these coordinates (check 6)

The star is an exact solution that moves with 0.1. The run starts with its own lapse and shift. The shift condition of the code,
∂ₜβ = ¾Γ̃ − ηβ, does not know this shift, lets it decay within a time 1/η and builds a new one. For slow changes the condition is a **diffusion equation** with the
constant D = 3/(4η). A star that moves needs a shift that falls like 4Mv/r far away, and diffusion fills such a field only to the distance √(Dt). What is still
missing at the star after the time t is therefore about 4Mv/√(πDt): it falls only as 1/√t, whatever the grid.

`evidence/lead/moving_star/theory.py` does this without approximation in the wave number: linear Einstein equations with the mass distribution of the actual star, the
two gauge conditions with η = 0.7, the star's place read as the solver reads it (the centroid of |φ|²). There is **no free parameter**.

| | low | medium | high | calculated |
|---|---|---|---|---|
| speed over the second half, too low by | 6.18 % | 6.13 % | 6.11 % | **6.10 %** |
| way behind the exact path at t = 96 | 1.604 | 1.602 | 1.602 | 1.812 |
| at t = 384 | 3.665 | 3.653 | 3.647 | 3.888 |

The remaining difference of the way, 0.2, arises in the first 50 units of time, where the star's own gravity (lapse 0.78 at its centre) is not small, and does not
grow afterwards. The missing speed of the runs falls as t to the power −0.53.

**Two runs made for this review** (own small grid, same star and speed; planned to t = 200, stopped at t = 96) differ only in the gauge. Exact way at t = 89.6: 8.96.

| t | behind the exact path, standard gauge | harmonic gauge |
|---|---|---|
| 25.6 | 0.64 | -0.01 |
| 51.2 | 1.08 | 0.02 |
| 89.6 | 1.59 | 0.00 |

With the harmonic gauge the star is never more than 0.03 off. The same star, equations and grid move at the right speed as soon as the shift condition is changed.

What follows:

- The verdict "failed" stands, because the criterion was fixed before the run. The other suspect that the plan names, a mistake in the shift terms of the field, is not needed.
- A repeat should ask for something that the gauge can give: the calculated path (committed before the run), or the speed from the star's momentum and energy, or
  a harmonic gauge, where the star's own shift is a solution.
- The same holds for every body that starts to move with the standard gauge, black holes too: the coordinate speed is too low by about 4Mv√(4η/(3πt)) at first.
  It is a property of the coordinates; waves far away do not know of it. A comparison of paths with another code is fair only with the same η and the same initial shift.

## 9.4 The outer edge: a drift that this review did not find

On 25 December the project showed that the outer edge makes the metric of a star at rest drift: with the edge rule that every run file has (the Sommerfeld condition with
the interior's own rate of change, power 1), the lapse at r = 22 rises by 8.5 % until t = 800 to 1,000; with the Sommerfeld condition alone by 0.10 %.
A switch is on `main` (`[evolution] outer_edge`), the default is unchanged, and the Author will decide after runs with black holes. **This review had read
that rule and called it a thing to keep**, because it leaves a constant metric alone. That is the same property seen from the other side.

What this review can add is the reason, and a third way to be tried. The rule adds to the Sommerfeld rate the interior's deviation from it, times (r_int/r)^p. For a field that
has settled, with one spacing h between the two points (`evidence/lead/outer_edge/algebra.py`):

| a settled field | rate left at the edge, Sommerfeld alone | with the interior's rate, p = 1 | p = 2 | p = 3 |
|---|---|---|---|---|
| a constant offset δ | −δv/r | **0** | −δvh/r² | −2δvh/r² |
| a tail q/r | 0 | 0 | 0 | 0 |
| a tail q/r² | +qv/r³ | −2qvh/r⁴ | −qvh/r⁴ | **0** |

So p = 1 is exactly the one power that does not feel a constant offset: nothing pulls the field back, and any small push adds up. Without the interior's rate the pull is strong,
but every tail that falls faster than 1/r is pushed.

**Tried on a small box** (spacing 1, edge at 24, one level; much coarser than the project's runs). Powers 2 and 3 were stopped after t = 300:

| change of the lapse at the centre, mean over | t = 100 to 200 | 200 to 300 | 300 to 400 |
|---|---|---|---|
| interior's rate, p = 1 (today) | +4.53 % | +8.10 % | +10.75 % |
| p = 2 | +4.28 % | +6.67 % | not run |
| p = 3 | +4.41 % | +6.77 % | not run |
| Sommerfeld alone | +4.54 % | +7.02 % | +7.79 % |

At t = 400 the lapse at r = 22 is 3.3 % too high with p = 1 and 0.08 % with Sommerfeld alone. So p = 2 and 3 do not show the extra drift up to t = 300. **That is a hint, not a result:**
the grid is coarse, the runs are short, and black holes were not tried. A question for the Author would be whether p = 2 may join the comparison that is planned (D103).

## 9.5 Where the project and this review work on the same thing

| Subject | State in the project | What this review adds | IDs |
|---|---|---|---|
| Star at rest: four cells instead of two for the metric at cell faces | D104: two stay the default; WENO-Z with four is being run for long, with the one-level fluid | on refined boxes the option makes the balance 5 % worse; fourth order from the points at cells and faces makes it 11 times better. **Say this before the long test is used to decide** | HYD-1, RW-20, 4.2 |
| Magnetised star, field at the outer edge | cause shown, six runs on a card queued, the Author decides after them | why `"gradient"` is right for every gauge wave; that a field which really leaves the box is treated better too (5.9 against 10 % error); that `"fixed"` gets worse with resolution | MAG-1, RW-27 |
| Boson and Proca stars that were wrong without an error | repaired on `main` (28e8939f) | the reviewer's bad cases were run again on `main`: all repaired. A cheap extra test, one integral, is in FLD-3 | FLD-3 |
| The tracked path of the holes runs ahead (first order in time) | found by the project beside another code, repair in work | **not found by this review.** It touches the places of the boxes; whether that matters for the head-on collision is open | MSH-4 |
| Horizon masses read with 2.7 cells to the radius | found by the project, a warning is in work | not found by this review; three other points on the horizon finder: it can return the inner of two surfaces, it takes the spin about the puncture, the default resolution differs between systems | ANA-2, ANA-9, ANA-10 |
| Head-on collision: 5 % too much energy in every reading | open; edge, spacing at the holes, dissipation weight and the way to infinity are out | nothing that explains it. Two things that act where the first difference between the codes sits, at the edge of the finest boxes: the interpolation in time there is of third order, and a box that has moved loses its older states and falls back to first order. MSH-3 measured that this error is small beside the coarse grid's own at today's spacings, so neither is a likely cause | MSH-3, MSH-4, RW-22 |
| Waves: polynomial or formula as the default | branch `plan/waves-default-0.16` | the polynomial multiplies an error of the mass by its weights, without a note; the formula does not | ANA-5, ANA-6, RW-27 |
| Format 4, the last free breaking change | in 0.16 | the only structural recommendation with a date: one table of keys, one start; and what should leave the format (`kind = "xcts"` for a single star, the default solver for punctures) | RW-10, IDA-1, IDA-2 |
| Several cards, two computers | vacuum on two computers in 0.16; stars and cosmology in 0.17 (D107) | the list of operations would carry them all; stars with random cuts are not tested by anything | RW-6c, MUL-1 |
| New rule D103: a better method is a "candidate improvement" with a score | decided | every entry of group C in `01_questions.md` is one. None may become a switch that stays: the better way replaces the old one | RW-20 to RW-27 |

## 9.6 What fits into 0.16

The project aims at 31 December to 2 January for 0.16. This is the reviewer's opinion, not a plan:

- **Fits:** repairs with effort S that keep every result, the published verdicts (VRF-A, VRF-B, VRF-C, VRF-H), the reference points (RW-1) for one or two systems, the emulated card in the automatic checks (RW-2),
  the report of asked-for and obtained masses (first step of RW-13).
- **Fits only if format 4 waits for it:** the table of keys (RW-10).
- **Does not fit:** everything else of group B, and any change of a method. They need their own plans.
