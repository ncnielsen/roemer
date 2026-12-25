# Where and when the two codes part: the star at rest

25 December 2026. Written and committed before the two states were compared by these tools. The runs: [../PLAN.md](../PLAN.md). **An investigation, not a check;** no criterion of that plan changes.

**In short, for the Author.** Both codes start from nearly the same star. We ask what differs first: inside, at the surface or outside. To see each step by itself, Roemer is put onto the *other code's* own state and makes one step; then the two results are compared.

## The data
The whole state of both codes after steps 0 to 4 (t = 0 to 0.5, step 0.125; half-width 12, spacing 0.5; 24³ points of one octant; 22 fields of the spacetime, the fluid's D, S_i, τ and ρ, v^i, p). A trial that existed before.
*Seen before* ([../PLAN.md](../PLAN.md), section 5): the starts differ by 2·10⁻⁷ in the fluid and 2·10⁻⁵ in lapse and χ; at the edge (r = 10 to 12) the lapse differs by 10⁻⁴ and χ by 3·10⁻⁴ at t = 0.5. Nothing else was looked at.

## The two views
1. **Step by step (the main one).** T_k is the other code's state after step k. Roemer makes one step from T_k, R(T_k), through the checkpoint file of the example `star_side_by_side`. Then **E_k = T_k+1 − R(T_k)**. The difference of the starts and all that has piled up drop out.
2. **The two runs as they are,** ours − theirs, less its value at the start. Later and larger, but it shows how the differences travel.

## Apart from the edge
In one stage a point feels at most 3 neighbours along each axis. The edge treatment acts on the outer three layers of points. After the three stages of *one* step it can have reached the 15th point from the centre plane, not the 14th or anything within. So in view 1 the **edge-free box**, all three coordinates ≤ 7.25 (the first 15 points, 0 to 14, along each axis), cannot know of the edge.
The box also holds parts of the surface and of the outside, along its diagonals (up to r = 12.6). In view 2 this holds after the first step only.

| Zone | r (the star ends at 8.125) |
|---|---|
| inside | < 7.125 |
| surface | 7.125 to 9.125 (two points to each side) |
| outside | > 9.125 |

Each in the box and beyond it, and in layers of thickness 1.

## The known differences, and what is done about them

| Known ([../PLAN.md](../PLAN.md), section 4) | What is done |
|---|---|
| outer boundary | the edge-free box |
| det γ̃ = 1 and tr Ã = 0 imposed there | both sides are brought to det γ̃ = 1, tr Ã = 0 before they are compared; what this takes away is shown |
| initial data | view 1 starts from theirs |
| Ricci tensor, one term | not taken away. At the start γ̃ is flat and Γ̃ is zero, so it cannot act in the first step at first order |
| reset at another density | not taken away. It can only act where ρ or D is within a factor 100 of the threshold 10⁻⁸ |
| W v reconstructed in place of v | not taken away. Its share is of the size v² |

## What counts
Sizes: 1 for the spacetime's fields and v; 1.28·10⁻³ for ρ, D, S_i, τ; 1.64·10⁻⁴ for p.

- **Parted:** |E| above 10⁻¹³ of the size somewhere in the zone. Below that it is rounding. For ρ, v and p, which rounding makes worse where the gas is thin, D, S_i and τ decide.
- **How much it matters:** the largest |E| over the largest change that Roemer itself makes to that field in that zone in the step (its *share*). Below 10⁻³ it is called small.
- **First:** by step, then by share. The order of the zones is the answer asked for.
- **Explained by a known difference** only if taking that difference away leaves at most 5 % (root mean square over the zone). Else it is said to be open.

**No cause is named from the fluid.** The naming of settings was proven for vacuum only. What the pattern suggests is called a *lead*, with the run that would show it.

## First, the tools: passed if
1. **The way through the checkpoint is exact:** from our own state after step k it gives our state after step k + 1 to the last bit, for k = 0 to 3.
2. **The edge-free box is free of the edge:** Roemer with another boundary condition (`bc=none`) from the same state differs beyond the box and not by one bit inside it.
3. **Planted differences are seen where they are**, in one step from T_1:
   dissipation 0.11 for 0.1: in the spacetime, and nothing above 10⁻¹³ in D;
   the Riemann solver HLLC for HLLE: in D, S or τ;
   atmosphere 1.1·10⁻¹⁰ for 10⁻¹⁰: at the surface or outside, and nothing above 10⁻¹³ inside r < 3.

If 1 or 2 fails, nothing further is looked at.

**Prediction.** Inside and outside the spacetime parts at first only by the constraints that are imposed; the first real parting is in the fluid at the surface, by the reset.

*The tools' checks, before anything else was looked at* ([check.txt](check.txt)): 1 and 2 passed, to the last bit. Of 3, two of three passed; **the dissipation missed**: D differs by 3·10⁻¹¹ and not by less than 10⁻¹³. The criterion was wrong, not the tool: in the second stage the fluid already feels the changed spacetime. It stays on record as missed. It also says how to read the results: a small difference in the fluid can come from the spacetime within one step.

---

# After the first look: Γ

*Seen* ([steps.txt](steps.txt), [state.txt](state.txt)): inside the star the pressure differs by the same 1.0·10⁻⁵ of itself everywhere, already in the start. From the other code's own ρ, p, D, S_i and τ follows **Γ = 2.00001** at every point and time. Its input file, which we wrote, says 2.0.

**Question.** Is that what parts the two inside? **Roemer's step from the same states with `gamma=2.00001`** (a new key of the example; the solver is unchanged, and the default stays 2).
**Explained** by the rule above: inside, in the box, at most 5 % (root mean square) is left in D, S, τ, p and K̂, in each of the four steps. Written before that run.
What is left then, inside and at the surface, is the next thing to look at.

*Result* ([steps_gamma.txt](steps_gamma.txt)). **Not met as a whole.** Γ explains p (1.4 % left), K̂ (1.5 %), the lapse (0.6 %) and χ (1 %). It explains nothing of D, S and τ (99 % left).

# The second look: the balance of the star at rest

*Seen:* inside, what is left in S is **the same in all four steps** (ratio 1.000, correlation 1.000), while the gas speeds up. So it does not come from the gas's motion. It lies in the balance between the pressure at the cells' faces and gravity's pull in the cells. D differs too, where only the solver at the faces acts on gas at rest.

**Candidates,** written before they were computed. A copy of our own equations for gas at rest, in Python, takes the other code's start and changes one thing. The predicted difference is (changed − ours) × dt, **with no number fitted**.

| | |
|---|---|
| the metric at a face | mean of α and γ_ij (ours); mean of α, χ and γ̃_ij; 4 points (−1, 9, 9, −1)/16 of α and γ_ij; the same of α, χ and γ̃_ij |
| derivatives of the metric in gravity's pull | 4th order (ours), 2nd, 6th |

**Rule.** D chooses the face alone, as the derivatives cannot touch it. A pair is a *lead* if, inside the box at r < 7.125, it leaves at most 10 % (root mean square) of both D and S in step 1. The copy is good enough if, with our own choices, it gives Roemer's change of S in that step to 10 %. Even then it is a lead, not a proof: the proof is Roemer itself with that change.

*Found in our own source, by reading:* (1) the reset compares D **without √γ**, which is ρW, so it is the same rule as the other code's for slow gas; the plan's "D is up to about twice ρ" does not apply. (2) Our thin gas has the pressure 10⁻⁶ ρ = 10⁻¹⁶; the other code's has K ρ² = 10⁻¹⁸. The plan says K ρ² for both.

*Result* ([balance.txt](balance.txt)). **The rule is not met:** with 4 points at the face only 0.5 % (α, χ, γ̃) or 1.6 % (α, γ_ij) of S is left, but 84 % of D. The derivatives of our 4th order fit; 2nd and 6th do not. The rule had a fault: this copy makes one stage only, and what a changed S does to D shows from the second stage on. And the thin gas's pressure moves D at the surface by 6.8·10⁻⁹, where the difference is 6.4·10⁻⁹.

**So once more, with all three stages** ([look_stages.py](look_stages.py)); the spacetime is held still during the step, in both. One or both of two changes: *4 points at the face* (either kind) and *the thin gas's pressure K ρ²*. Written before the run:
- the copy is good enough if with our own choices it gives Roemer's change of D, S and τ to 5 % inside;
- a *lead* for a zone if at most 10 % of D, S and τ each is left there (inside: r < 7.125; surface: 7.125 to 9.125; both in the box), again with no number fitted.
