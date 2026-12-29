"""Stability scan (plan, section 8): noise in every field, no accuracy looked at. Usage: scan.py T_IN_L N[,N..] BC[:EDGE[:FAMILY]] ...
EXTRA="strength,layers,faces" in the environment: more dissipation near at least that many faces.
LAYER="strength,width": constraint damping that rises towards the boundary.
KAPPA1=number: constraint damping, not in a replaced equation.
SAVE=FILE.json: the largest value against time, added to that file."""
import json
import os
import sys
import numpy as np
import cube as q
from forms import rk4

t_l, ns = float(sys.argv[1]), [int(v) for v in sys.argv[2].split(",")]
L = 6.0
extra = [float(v) for v in os.environ["EXTRA"].split(",")] if "EXTRA" in os.environ else None
layer = [float(v) for v in os.environ["LAYER"].split(",")] if "LAYER" in os.environ else None
kappa1 = float(os.environ.get("KAPPA1", 0))
for spec in sys.argv[3:]:
    bc, edge, fam = (spec.split(":") + ["e1", "sbp"][len(spec.split(":")) - 1:])[:3]
    for n in ns:
        m, c = q.build(n, L, bc, fam, edge, extra=extra, layer=layer, kappa1=kappa1)
        rng = np.random.default_rng(1)
        u = rng.uniform(-1, 1, (22, c.npts))
        for o in (10, 16):
            u[[o, o + 3, o + 5]] -= (u[o] + u[o + 3] + u[o + 5]) / 3
        dt, log = c.h / 4, []

        def look(t, v):
            log.append((t / L, np.abs(v).max()))
            return log[-1][1] > 1e8

        rk4(m, u.ravel(), dt, int(round(t_l * L / dt)), max(1, int(L / dt)), look)
        t, a = np.array(log).T
        at = lambda f: a[np.argmin(np.abs(t - f * t_l))]
        last = a[t > .75 * t_l].max() if t[-1] >= t_l * .99 else np.inf
        third = a[(t > .5 * t_l) & (t <= .75 * t_l)].max() if t[-1] > .5 * t_l else np.nan
        print(f"{bc:6s}{edge} {fam:7s} N={n:3d} end t/L={t[-1]:6.1f} max at 10 L {at(10 / t_l):.2e}, half {at(.5):.2e}, 3/4 {at(.75):.2e}, end {a[-1]:.2e}"
              f" | kappa1={kappa1:g} end/10L {a[-1] / at(10 / t_l):.3f} (at most 10), largest of last quarter/third {last / third:.3f} (at most 1.2)", flush=True)
        if "SAVE" in os.environ:
            p = os.environ["SAVE"]
            d = json.load(open(p)) if os.path.exists(p) else {}
            d[f"{bc} {edge} {fam} {n}" + (f" kappa1={kappa1:g}" if kappa1 else "")] = dict(t_over_L=[round(float(x), 3) for x in t], largest=[float(f"{x:.4g}") for x in a])
            json.dump(d, open(p, "w"))
