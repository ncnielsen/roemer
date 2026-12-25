# Where and when the two codes part: the star at rest (results)

25 December 2026. Rule and criteria: [PLAN.md](PLAN.md), each part committed before it was computed. Both codes from t = 0 to 0.5, spacing 0.5, half-width 12. **An investigation, not a check. For the fluid nothing here is a proven cause.**

**In short, for the Author.** The two codes part in the very first step, in three places at once, for three reasons that fit the numbers:
- **Inside** they disagree by 1 % on the small force that is left when pressure and gravity cancel. It fits a finer average of the gravity field between two cells in the other code: four points, where we take two.
- **At the surface** they disagree by 3 % on the change of the density. It fits the pressure of the thin gas around the star: ours is 100 times higher.
- **Outside** they agree to rounding, until the grid's edge makes itself felt. The edge is the largest difference of all.

Besides, the other code ran with Γ = 2.00001 where its input file says 2.0.
All of these are small. Whether they matter after a long time is not shown here.

## What parts first
Roemer makes one step from the other code's own state, and the two results are compared. The table is step 1, in the box that the edge cannot have reached. *Share* is the difference over the change that Roemer makes in the step.

| Zone | Largest differences (share) | Fits |
|---|---|---|
| inside, r < 7.125 | v 1.2 %, p 1.1 %, S 1.0 %, Γ̃ 1.0 %, shift 1.0 %, lapse 1.0 %, K̂ 0.9 %; D, τ 0.06 % | Γ (p, K̂, lapse, χ); the average at the faces (S, v, D, τ) |
| surface, 7.125 to 9.125 | D and ρ 3.4 % (at r = 7.8); p 0.7 %, S 0.4 % | the thin gas's pressure (D); the average at the faces (S) |
| outside, beyond 9.125 | the same to rounding in χ, Ã, Γ̃, lapse, shift, D, S, ρ, v; K̂ and Θ 3·10⁻¹³ and 6·10⁻¹³; p and τ of the thin gas | — |
| beyond the box, r > 9.125 | χ 8·10⁻⁵, lapse 3·10⁻⁵, Θ 8·10⁻⁶; share 100 % | the known edge condition; not tested here |

- **S inside is the same difference in all four steps** (ratio 1.000), so it comes from the balance at rest, not from motion.
- D at the surface falls to half by step 4.
- With both runs as they are, at t = 0.5: χ differs by at most 4·10⁻⁹ inside, 2·10⁻⁸ at r = 8 to 9 and 3·10⁻⁴ at the edge ([runs.txt](runs.txt)).
- det γ̃ = 1 and tr Ã = 0, which the other code imposes, do not matter here: 6·10⁻¹³ in γ̃.

## The leads
A copy of our equations for the fluid, over the three stages of step 1, with nothing fitted ([stages.txt](stages.txt)). With our own choices it gives Roemer's step to better than 0.05 %. What is left of the difference, root mean square:

| Changed in the copy | inside: D | S | τ | surface: D | S | τ |
|---|---|---|---|---|---|---|
| thin gas's pressure K ρ² | 100 % | 100 % | 100 % | 4.8 % | 99.5 % | 98.2 % |
| 4 points at the faces (α, χ, γ̃) | 2.7 % | 0.0 % | 0.7 % | 100.2 % | 4.1 % | 13.9 % |
| **both** | **0.7 %** | **0.0 %** | **0.7 %** | **4.6 %** | **0.1 %** | **0.6 %** |
| both, with 4 points of α and γ_ij | 1.9 % | 1.7 % | 1.8 % | 4.6 % | 0.7 % | 0.7 % |

The criterion was at most 10 % each: met in both zones. All steps after the first were not put through the copy.

| Lead | The run that would show it |
|---|---|
| 4 points of α, χ, γ̃ at the faces | Roemer with this as an option, one step from the same four states, then the long run beside ours |
| the thin gas's pressure | Roemer with the thin gas at K ρ², the same way |
| Γ = 2.00001 | both runs with the same Γ. In Roemer it is shown: `gamma=2.00001` leaves 1.4 % of p. *Why* the other code has it, its set-up must say |
| the edge | a larger grid, or the other code's condition in ours |

## Missed, and wrong before
- **The tools' third check missed in one of three:** dissipation does reach D within a step, by 3·10⁻¹¹. The criterion was wrong.
- **Γ alone missed its criterion:** it leaves 99 % of D, S and τ.
- **The first copy missed its criterion** (84 % of D left). It made one stage where three are needed.
- **The prediction was wrong.** It named the reset. By our own source the reset uses D without √γ, that is ρW, so for slow gas it is the other code's rule. *The table of known differences in [../PLAN.md](../PLAN.md) needs that correction, and one more: our thin gas has the pressure 10⁻⁶ ρ, not K ρ².*

## Limits
One star, one spacing, four steps. No source of the other code was read; the leads come from the numbers. Not run on a card. No change to the solver; the example `star_side_by_side` has the new key `gamma`.

To repeat: `star_steps.py check | state | steps | runs`, `look_balance.py`, `look_stages.py`; how, in their first lines.
