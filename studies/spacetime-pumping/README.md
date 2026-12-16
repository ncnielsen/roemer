# Study 1: spacetime pumping

Can a ring of light sources, fired in a rotating sequence, pump rotation into spacetime and make
it accumulate, as a laser builds up light between its mirrors? Presented on the website under
[Studies](https://numericalsolution.com/studies.html) (goal, science, plan, results, progress).

## Status: completed (16 December 2026)

The owner concluded the study on 16 December 2026, on the basis of item 2 of the independent review of that
day by Claude Fable, an AI model
(`context_ai_assisted_development/08_documentation/reviews/fable_review_2026-12-16.md`). The remaining
Phase D runs are cancelled (`runs/phase_d/CANCELLED.md`); results, run files and checkpoints are kept.

## Conclusion

No: empty spacetime stores no rotation. But two things last.

1. **Spacetime keeps no rotation.** After the light has passed, the geometry's own share S_V (the
   Killing-defect storage, free of constraint error) falls to 0.1% of its peak on all three grids of the
   rate-1.5 series, and to 0.03% in the equal-turn runs at three strengths (review 2.4). The result rests
   on S_V; the earlier "|ν|/ε ≤ 0.003" was the signed average of an oscillation and is withdrawn. For weak
   pumps this follows from a theorem (J. Speck, arXiv:1009.6038); the study shows it up to ε = 0.27, at the
   strongest strengths for the centre only, because some light was still inside the outer sphere when
   those runs ended.
2. **What lasts is an angle.** A gyroscope at the centre is turned by each turn of pulses, about 5–6·ε
   radians per turn, adding up, with no gain and no threshold: space at the centre has been turned, but is
   no longer turning. Measured in the review's own linear-gravity runs (review 2.2); in the study's own runs
   it is only estimated from the light's momentum (`omega_qs`, about 2.9·ε per turn).
3. **The only rotation that lasts by itself is a black hole.** In the review's own Einstein–Maxwell runs,
   four pulses fired together collapse into a spinning black hole holding nearly all the rotation: at
   ε = 0.7 confirmed on two grids (mass 2.056, spin 0.76), at ε = 0.5 very likely; the threshold lies
   between 0.3 and 0.5 (review 2.6). It is the subject of a new planned study,
   `studies/rotating-light-collapse/`. For a ring of 1 m radius, ε = 0.7 is light weighing half as much as
   Jupiter. This is classical physics; whether quantum effects prevent it is disputed (Page 2025,
   arXiv:2505.16202, against Álvarez-Domínguez et al. 2024, Phys. Rev. Lett. 133, 041401, arXiv:2405.02389).

Corrections from the review:
- **2.1** "Spacetime is dragged in the pump's direction" (P4) was an estimate (`omega_qs`). The evolved
  overlap part, the only part of the pre-registered measure the Phase B runs contain, has the opposite
  sign, which is correct: overlapping pulses drag less, agreeing with theory to 13%. The direction itself
  was not measured by the study. This is an exception to "predictions and decision rules written down
  before the runs".
- **2.3** The growth at the faster rate is numerical, settled by the identity
  J_K = L_z + S_V + (momentum-constraint error); the error converges at order about 3 (2.9 to 3.3).
- **2.5** S_V's peak is resolved better than stated: 2.34, 2.81, 2.96 × 10⁻⁶ on the three grids, order about
  3.4, extrapolated about 3.1 × 10⁻⁶. Only the small later turns are unresolved.

The draft paper is `docs/paper/paper.tex`.

| Where | What |
|---|---|
| `src/`, `examples/` | The crate `numerical-relativity-pump` (published): light pulses and pump trains, the nonlinear and linear runners, run files |
| `runs/phase_d/` | Run files and queue scripts of the Phase D series |
| `results/phase_b/`, `phase_c/`, `phase_d/` | Data and write-ups; `results/phase_d/README.md` records every finding with its runs |
| `tools/` | Analysis (Python, standard library): `phase_d_ladder.py` and the earlier phase tools |
| `docs/` | The research plan (`spacetime_tornado_plan.tex`/`.pdf`) and its figures |

Reproducing a run: see the user guide, chapter "Reproducing the study"
(`docs/guide/src/reproducing.md` at the repository root). The Phase D series on the GPU machine
used the frozen code of tag `phase-d-production` (old layout, `simulation/`).
