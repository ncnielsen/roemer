# How far away does the outer edge have to be? Plan and criteria

Written 30 December 2026, before any run of `runs/` and before any run of the wave. It is part N4 of
[the plan after 0.18](../../context_ai_assisted_development/08_documentation/plan_after_0.18.md) and carries out decision D66: the condition at the outer edge stays as it is, the edge is moved
outwards by coarse levels, and the guide gets a measured rule for how far. What was known before is in
[plan_outer_boundaries.md](../../context_ai_assisted_development/08_documentation/plan_outer_boundaries.md), section 11, and in [outer-edge](../outer-edge/README.md).

## The question

A user wants to know by how much the outer edge changes the numbers that are read from a run: the mass of a black hole's horizon and the constraint error near it, the waves on a sphere,
a star's central density and rest mass. And from when on.

## The measure

Every problem is run with the edge at several distances, and once with an edge so far away that nothing from it can arrive before the end. **The error of a run is its difference from that far run**
at the same times. The error of the grid itself is in both and drops out. The edge is moved **by adding coarser levels only**: the finest box, the points of every box, the time step on every shared level,
the gauge and everything that is measured are the same. So each doubling of the distance is one level more.

- **Distance** L is the half-width of the coarsest level. It is counted in m: the mass of the hole (Christodoulou, in the far run) or of the star (from its equations), and for the wave in flat space, which has no mass, the width of the wave.
- **Error** E is the largest relative difference for 0 ≤ t ≤ 2.2 L. In earlier runs a star's centre was disturbed at 1.4 L, and the first kick was over by 2.2 L.
  Horizon mass and central density: over the far run's first value. Rest mass: the change since the start, over the first value, because the thin gas counted at the start fills a larger box.
  Constraint (rms of H in a shell round the hole): over the far run's at the same time. Wave: over the largest value of the far run.
- **The first signal.** The condition acts on the outermost three points of the coarsest level. The innermost of them is 2 h from the face, h being the coarsest spacing. Light and gravitational waves need the time L − 2h − r to the radius r.
  Changes of the lapse travel √2 times faster in the usual slicing (1+log), so nothing is expected before **(L − 2h − r)/√2**. The far edge is chosen by this earlier time.

Each problem is run with three kinds of edge: `interior_rate` with `fall_off` 1 (the default, "rate"), `sommerfeld`, and `interior_rate` with `fall_off` 3 ("cubed"). The far run has "cubed"; as nothing arrives from it, its kind is of no account.

## The rule and its criteria

The form of the rule: **E = A (m/L)^p**, one A and one p for each quantity and each kind of edge. p comes from least squares of the logarithms, then A is raised until no point of the fit lies above the rule.

| | Criterion | If it is missed |
|---|---|---|
| **D1** | Before (L − 2h − r)/√2 the difference is at most 1 % of its largest value up to 2.2 L, for every run and every quantity that belongs to a place (r = 0 for the central density, 1 for the horizon, the outer radius for the shell, the sphere's radius for a wave) | `roemer check` may not call this time the first at which a signal arrives |
| **D2** | The error falls at least by a factor 2 at each doubling of the distance | no rule for this quantity and edge |
| **D3** | Every point lies within a factor 2 of the power law of least squares; at least three distances | no rule for this quantity and edge |
| **D4** | **Blind:** in a case that was not used for the rule the error is at most 2 times what the rule says | the rule is not given to users |
| **D5** | **Blind:** and at least a tenth of it, so that the rule says something | the rule is given as an upper limit only |

The rule is kept in `results/` and committed **before** the runs of its blind case begin; `judge.py` refuses to write over it.
`roemer check` gets an error to expect only for a quantity and an edge that meet D2, D3 and D4, and only within the distances that were measured.

**Predictions.** D1 is met. The central density falls with p between 3 and 4, as between 12 and 24 in December (6.3 to 0.61 %). The horizon mass and the constraint fall with p about 2. The wave falls with p between 2 and 4. "rate" is the worst for the hole, "cubed" the best.

## The runs

**The cheap part**, on the processor with 2 threads. The times are estimates for this laptop under the load of other work, from two probes made before this plan: 9.3 µs per point and stage for the vacuum (flat space, seven levels) and 19 µs for a star (another
star, ρ_c = 0.001, to t = 3; nothing but the time and the program's own log was read).

| Problem | Finest box | Edges | To t | Memory | Time of one run |
|---|---|---|---|---|---|
| `star`: ρ_c = 0.00128, mass 1.400 | 25³, spacing 1.0 | 12, 24, 48; far 192 | 24, 52, 104; 104 | 0.04 to 0.2 GB | 1.4, 4.6, 10.8; 12 min |
| `wave`: Teukolsky's quadrupole wave, amplitude 10⁻⁶, width 2, in flat space, Ψ₄ on r = 2 | 25³, spacing 1/3 | 4, 8, 16; far 64 | 8, 16, 34.7; 34.7 | 0.02 to 0.12 GB | 0.5, 1.4, 3.5; 3.9 min |
| `hole`: a puncture of mass 1 at rest | 25³, spacing 0.125 | 6, 12; far 48 | 12, 26; 26 | 0.07 to 0.15 GB | 3.3, 7.6; 7.9 min |
| `blind-star`: ρ_c = 0.002, mass 1.574 | 25³, spacing 0.9 | 21.6; far 86.4 | 46.8 | 0.08 to 0.17 GB | 4.6; 5.8 min |
| `blind-wave`: width 3 | 25³, spacing 1/3 | 8; far 32 | 17.3 | 0.05 to 0.1 GB | 1.5; 1.9 min |

Together 63 + 20 + 40 + 20 + 6 = 149 minutes. They run in this order; the rules of `star` and `wave` are kept after the first three problems. No run begins once 3 hours have been used (`SECONDS_ALLOWED=10800`); what is left then is listed as not done.

**What the cheap part cannot do**, known beforehand:

- The hole has two distances only, so D3 is not judged and it gets no rule here. Its grid has 8 cells per mass, fewer than the 10 that the guide asks for, and `roemer check` warns that the horizon may grow out of the finest box; rows without a horizon are left out.
- The star has 8 cells to its radius. Whether the rule depends on the spacing is a question for the longer runs.
- The time of the output is a multiple of the far run's coarsest step (4 for the star, 2 for the hole, 2.67 and 1.33 for the waves), so the time of arrival is known to that only.
- The wave runs through flat space. Waves round a mass are in the longer runs.

**The longer runs**, prepared and not run: one command each, on one card with 24 GB (`[device] kind = "gpu"` is in the files; on a processor change it to "cpu", no value differs). Every file has a `[checkpoint]` table: the state is saved every 10 minutes, and the same command goes on from it.

| Problem | Finest box | Edges | To t | Memory (card) | All runs, card | One run, 2 threads of this laptop |
|---|---|---|---|---|---|---|
| `long-star`: the star at half the spacing | 49³, 0.5 | 24, 48, 96; far 384 | 52, 104, 208; 208 | 0.9 to 1.9 GB (0.7 to 1.1) | about 5 min | 1.2, 2.7, 5.8; 6.1 h |
| `long-blind-star` | 49³, 0.45 | 21.6, 86.4; far 345.6 | 46.8, 187.2; 187.2 | 0.6 to 1.9 GB (0.7 to 1.1) | about 5 min | 1.2, 5.8; 6.1 h |
| `long-hole` | 65³, 0.1 | 25.6, 51.2, 102.4; far 409.6 | 54.4, 112, 224; 224 | 1.7 to 3.5 GB (0.9 to 1.9) | about 1.2 h | 12, 25, 50; 51 h |
| `long-spin`: bare mass 1, spin 0.8; rings, so it sends out waves, read at r = 10, 20, 40 | 65³, 0.1 | as `long-hole` | as `long-hole` | the same | about 1.2 h | the same |
| `long-pair`: two punctures of 0.6 inside one horizon, waves at r = 10, 20 | 65³, 0.05 | 51.2; far 204.8 | 112 | 2.6 to 3.5 GB (1.4 to 1.9) | about 0.8 h | 50; 51 h |

The card's times are from recorded steps of an RTX 4090 (four levels of 65³ points: 0.58 s a coarse step; a star of 49³ points: 10.7 ms a step), without the time for horizons and waves.
Rules and blind cases there: `long-star`, blind `long-blind-star`; `long-hole` (horizon mass, constraint), blind `long-spin`; `long-spin` (waves), blind `long-pair`. The criteria are the same. Comparing `long-star` with `star` at the edges 24 and 48 shows what the spacing does; that is reported, not judged.

## Correction, 30 December 2026, 21:30: the first runs of the wave do not count

The far run of `wave` gave no numbers from t = 32 on. My program for the wave had taken the usual damping of the shift, η = 2, and the coarsest time step of that run is 2.67: η Δt is 5.3, where run files are refused above 2.
The program did not check it. The judge compared with these values and called D2 met, which was a fault of its own; it now refuses values that are not numbers. No error of the wave has been seen: every one came out as "nan" (`results/wave_first_runs.txt`).
**Changed:** η = 0.5 in every run of `wave` and `blind-wave`, and the program refuses more than 2 and stops at the first value that is not a number. **Not changed:** the grids, the edges, the times, the criteria.
The ten runs are made again after `hole` and `blind-star`, within the same 3 hours, which the first ones count in; if the time does not suffice, what is missing is listed as not done.

## Commands

From the top of the repository, with everything committed; FOLDER lies outside it:

```sh
cargo build --release -p roemer && cargo build --release -p roemer-core --example outer_distance_wave
python3 verification/outer-distance/test_judge.py
SECONDS_ALLOWED=10800 verification/outer-distance/run.sh FOLDER star wave hole
python3 verification/outer-distance/judge.py fit FOLDER star --write     # and wave; hole without --write; then commit results/
SECONDS_ALLOWED=10800 verification/outer-distance/run.sh FOLDER blind-star blind-wave
python3 verification/outer-distance/judge.py blind FOLDER blind-star star
python3 verification/outer-distance/judge.py blind FOLDER blind-wave wave
```

A surprising result is reported without a cause. If a criterion is missed, it stays missed; no criterion, window or form of the rule is changed after a run.

## Longer runs, 31 December 2026, 00:24: the rules before their blind cases
Run on a rented RTX 3080 Ti; the waves on two processor threads. The rules are committed here before a blind case begins.

- **`long-star`, central density:** D1, D2 and D3 are met for all three edges. The change is 243 (m/L)^3.53 with the default edge, 95.1 (m/L)^3.13 with `sommerfeld` and 2.93 (m/L)^3.25 with `fall_off = 3`. At half the spacing the default edge at 24 changes the density by 0.80 %, not by 1.19 %.
- **`long-star`, rest mass:** D2 is missed for all three edges. The changes are at most 3.1·10⁻⁷.
- **`wave`:** D2 is missed for all three edges and D3 for two of them. The change grows from the edge at 4 to the edge at 8 with the default and with `fall_off = 3`, and falls 7 to 8 times from 8 to 16. So there is no rule for the waves from these three distances.

**`blind-wave`, 31 December, 01:22:** D1 is met for all three edges. D4 and D5 cannot be judged, because no rule was kept. With the edge at 8 the wave changes by 5.3 % (default), 3.7 % (`sommerfeld`) and 5.0 % (`fall_off = 3`).

**`long-blind-star`, 31 December, 01:49:** every criterion is met. The central density changes by 0.48 to 1.70 times what the rule of `long-star` says (0.1 to 2 allowed), for all three edges at 21.6 and 86.4. The edge at 21.6 is a little nearer than the distances the rule was made from.

**`long-hole`, the same time:** D1 is met in all 18 cases. **There is no rule for a hole.** The irreducible mass misses D2 with all three edges: it changes by 1.6·10⁻⁴ to 5.0·10⁻⁴ with the edge at 25.6 and still by about 1·10⁻⁴ at 102.4, so moving the edge away helps little there. The constraint falls 8 to 13 times from 25.6 to 51.2 and then only 1.1 to 2.6 times. It meets D2 and D3 only with `sommerfeld`: 5140 (m/L)^2.14. This rule is kept for the blind case `long-spin`, which begins after this commit.

**`long-spin`, 31 December, 03:26:** the one rule that `long-hole` gave, for the constraint with `sommerfeld`, meets every criterion: 0.19 to 0.26 of what it says. For a spinning hole it is thus four to five times too cautious.
**Rules from `long-spin`,** made after that and before the end of `long-pair`: the constraint with the default edge, 157 (m/L)^1.70, and with `sommerfeld`, 1180 (m/L)^2.11; the wave at r = 20 with `sommerfeld`, 292 (m/L)^3.35.
**None** for the irreducible mass, for the wave at r = 10, for the wave at r = 20 with the other two edges, or for `fall_off = 3` at all. The wave at r = 40 has only two edges outside it, so D3 cannot be judged and it gets no rule.
The blind case `long-pair` began at 03:25.

**`long-pair`, 31 December, 04:27, against the rules of `long-spin`:** two criteria are missed. The constraint changes by 9.2 times (default edge) and 7.3 times (`sommerfeld`) what the rules say; 2 times is allowed. **Both rules for the constraint fall,** so no rule for the constraint is kept for holes.
The rule for the wave at r = 20 with `sommerfeld`, 292 (m/L)^3.35, meets every criterion (0.53 of it, one edge only).

**The end of these studies.** A rule passed on a second problem for the central density of a star at rest (all three edges, two spacings) and for the wave of a hole at r = 20 with `sommerfeld`. The second is not put into `roemer check`: it was tested with one edge and one radius, and it is not for the default edge.
For all other quantities the measured numbers stand here, and `roemer check` gives no expected change.
