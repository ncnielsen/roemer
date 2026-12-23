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
| `face.py`, `edge.py` | eigenvalues for one flat face and for one edge |
