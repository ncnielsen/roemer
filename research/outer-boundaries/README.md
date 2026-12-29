# Outer boundaries: which condition absorbs and preserves the constraints on a cube?

A model for roadmap item 7c. Plan, literature, marks: [`plan_outer_boundaries.md`](../../context_ai_assisted_development/08_documentation/plan_outer_boundaries.md),
sections 8 and 9. The model is Z4c linearised about flat space; nothing in the solver is changed or used. Python with NumPy and SciPy, processor only.

| File in `tools/` | Content |
|---|---|
| `ops.py`, `forms.py` | difference operators with a symmetry and an outer boundary; linear forms as sparse matrices; RK4 |
| `sphere.py`, `judge_sphere.py` | the radial system; S1, S2 |
| `cube.py`, `judge_cube.py` | the 22 fields on an octant of a cube, all conditions; K2, K3, K4 |
| `check_equations.py` | the discrete equations carry the constraints at 4th order |
| `scan.py`, `where.py` | noise in every field; where a growing mode sits |
| `trace.py` | what grows in the scan of `scan.py`, with the same noise (`where.py` starts from noise with a trace, which that scan does not have) |
| `face.py`, `edge.py` | eigenvalues for one flat face and for one edge |
| `gauge_sphere.py` | the violation that a clean pulse in the lapse makes at the boundary (no mark) |
| `plane_wave.py`, `face_scan.py` | constraint damping without a boundary; C3 on one flat face |
| `run_all.sh` | the judged runs as queued |
| `figure.py` | the website's figure, from `results/noise_series.json` (the scans of today's condition and C3e5 repeated to 40 L with the series kept; same values) |
| `judge_distance.py` | marks D1–D4: how the boundary's disturbance of a star falls with the distance (section 11 of the plan) |

`runs/` holds the four run files for it: a star in equilibrium with the boundary at 12, 24 and 48. **Not yet run.**

## Result

**The recommended condition failed.** Every constraint-preserving condition tried on the cube is unstable; today's Sommerfeld band is not. In spherical symmetry the same idea
works: a clean pulse makes a hundred times less violation than with today's condition, and it converges. Marks, numbers and what follows: section 10 of the plan.

| File in `results/` | Content |
|---|---|
| `sphere.json`, `gauge_sphere.json` | S1, S2; the lapse pulse |
| `cube_LABEL_N.json` | K2, K3, K4 with time series. Labels: `today`; `B-biased`; `C3e5`; `BL-biased`; `todayL` (today's with a damped layer that leaves the last three points free) |
| `noise_today3_*`, `l2_today3.txt`, `cube_today3_*`, `gauge_sphere_today3.json` | today's band with power 3 |
| `noise_E1_*`, `noise_E2_*`, `l2_E1_E2.txt`, `gauge_sphere_E1_E2.json`, `trace_*` | the conditions of the specification for 0.18, on the outermost layer (E1) and in the band (E2); `k0` and `k002`: κ₁ = 0 and 0.02 |
| `sphere_scan_log.txt` | K1 to 100 L, after the lines of the sphere. The first pair of B lines is B, the second is BL (`LAYER=3,2`) |
| `stability_scans.txt` | the shorter noise scans, copied from the terminal |
| `face_scan.txt`, `plane_wave.txt` | eigenvalues |

The queue of `run_all.sh` was stopped by hand once K1 had decided: N = 48, K1 at N = 24 and the last loop were not run.

## Second question: four fields under a condition, the metric free (0.18)

[Specification](../../context_ai_assisted_development/08_documentation/spec_outer_edge_0.18.md), outcome in its section 10. **Both placements miss the noise criterion L1:** in today's band (E2) the noise grows without end; on the outermost layer alone (E1)
it stays small but still grows at 100 crossing times with 16 points per half side. So nothing of them was written in the solver.

**Today's band with the interior's rate falling off as 1/r³ (`today3`) meets it in every case:** the noise dies out to rounding (`noise_today3_*`, `l2_today3.txt`; section 12 there).

```
cd research/outer-boundaries/tools
python3 scan.py 100 12,16 E1:e1:sbp E2:e1:biased && KAPPA1=0.02 python3 scan.py 100 12,16 E1:e1:sbp E2:e1:biased
python3 gauge_sphere.py E1:sbp E2:biased
python3 judge_cube.py E1 E1 e1 sbp - 24 && python3 judge_cube.py E2 E2 e1 biased - 24        # and 36
```

## Reproduce

```
cd research/outer-boundaries/tools
python3 check_equations.py
python3 judge_sphere.py && python3 gauge_sphere.py
python3 scan.py 100 12,16 today:e1:biased C3:e5:sbp && LAYER=3,2 python3 scan.py 100 12,16 B:e1:biased
python3 judge_cube.py today today e1 biased - 24        # label, condition, edge rule, stencils, layer, N
```

Set `OMP_NUM_THREADS=1`. A run of `judge_cube.py` took about 3 minutes at N = 24 and 10 to 20 at N = 36 on a laptop with other work on it.

On the website: `research/outer-boundaries/`. No film: the outcome is a table of numbers and growth rates. A plot of the growing edge mode would be the picture to make if the question is taken up again.
