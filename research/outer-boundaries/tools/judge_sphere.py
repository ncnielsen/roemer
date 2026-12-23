"""S1 and S2 of the plan, section 8. Writes results/sphere.json."""
import json
import os
import numpy as np
import sphere as s

R, OUT = 20.0, os.path.join(os.path.dirname(__file__), "../results")
res = {}
for bc, family in (("today", "biased"), ("B", "sbp"), ("B", "biased"), ("C1", "sbp"), ("C1", "biased"), ("D", "sbp"), ("D", "biased")):
    runs = []
    for n in (101, 202, 404):              # h = 20 / (n - 1/2): 0.199, 0.0993, 0.0496
        o, cm, ln = s.run(n, R, bc, 40.0, family, every=4)
        runs.append((np.array([a[0] for a in o]), np.array([a[1] for a in o]), [a[2] for a in o], cm, ln))
    # S1: the violation left inside 0.8 R after the pulse has gone
    left = [float(e[(t >= 26) & (t <= 40)].max()) for t, e, *_ in runs]
    # S2: the constraint fields on a common grid, differences between resolutions, norm over r <= 16, largest for 26 <= t <= 40
    rc = np.linspace(0.5, 16, 311)
    d = [0.0, 0.0]
    for t in np.arange(26, 40.01, 1.0):
        f = []
        for run in runs:
            # interpolate in time between the stored steps, cubic
            tt, us, cm, ln = run[0], run[2], run[3], run[4]
            i = min(max(int(np.searchsorted(tt, t)) - 2, 0), len(tt) - 4)
            w = [np.prod([(t - tt[i + k]) / (tt[i + j] - tt[i + k]) for k in range(4) if k != j]) for j in range(4)]
            u = sum(w[j] * us[i + j] for j in range(4))
            from scipy.interpolate import CubicSpline
            f.append(np.array([CubicSpline(ln.x, v)(rc) for v in (cm @ u).reshape(4, -1)]))
        for j in range(2):
            d[j] = max(d[j], float(np.sqrt((rc**2 * ((f[j] - f[j + 1])**2).sum(0)).sum())))
    res[f"{bc} {family}"] = dict(h=[r[4].h for r in runs], left=left, start=float(runs[1][1][0]), difference=d, order=float(np.log2(d[0] / d[1])))
    print(bc, family, res[f"{bc} {family}"], flush=True)
json.dump(res, open(f"{OUT}/sphere.json", "w"), indent=1)
