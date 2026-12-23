"""The check at 16 cells per mass against the marks of PLAN.md, section 5. usage: judge_c16.py FOLDER (with C16/C16.h5 and C16w/C16w.h5)"""
import sys
import h5py
import numpy as np

runs = [h5py.File(f"{sys.argv[1]}/{n}/{n}.h5") for n in ("C16", "C16w")]
print("result:", [r.attrs.get("result", "?") for r in runs])
shells = [g for g in runs[0] if g.startswith("constraints")]
assert len(shells) == 2, list(runs[0])
for g in shells:
    for c in ("H_rms", "M_rms"):
        m = [r[g][c][()][(r[g]["t"][()] >= 20 - 1e-9)].mean() for r in runs]
        q = m[1] / m[0]
        print(f"{g} {c}: mean over t = 20 to 40: {m[0]:.4e} without, {m[1]:.4e} with, ratio {q:.3f}; predicted 0.7 to 1.3: {0.7 <= q <= 1.3}; speaks against: {q > 1.5}")
h = [(r["horizon"]["t"][()], r["horizon"]["M_irr"][()], r["horizon"]["residual"][()]) for r in runs]
for (t, m, s), n in zip(h, ("without", "with")):
    print(n, "horizon", [(float(a), round(float(b), 6)) for a, b in zip(t, m)])
both = [a for a in h[0][0] if a in h[1][0] and a >= 20 and np.isfinite(h[0][1][h[0][0] == a][0]) and np.isfinite(h[1][1][h[1][0] == a][0])]
at = lambda k, t: float(h[k][1][h[k][0] == t][0])
print("times with both horizons:", [float(b) for b in both])
print(f"largest relative difference of M_irr: {max(abs(at(1, t) / at(0, t) - 1) for t in both):.3e} (predicted < 2e-3)")
d = [at(k, both[-1]) / at(k, both[0]) - 1 for k in (0, 1)]
print(f"drift of M_irr from {both[0]} to {both[-1]}: {d[0]:.3e} without, {d[1]:.3e} with; speaks against: {abs(d[1]) > 1.5 * abs(d[0]) and abs(d[1]) > 1e-3}")
for r, n in zip(runs, ("without", "with")):
    x = np.array([r["track"][c][()][-1] - 0.03 for c in ("x1", "y1", "z1")])
    print(n, "distance from the start at the end", float(np.sqrt((x**2).sum())))
