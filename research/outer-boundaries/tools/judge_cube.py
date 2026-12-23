"""K2, K3, K4 of the plan (section 8, and the second round) for one condition and one N.
Usage: judge_cube.py LABEL BC EDGE FAMILY LAYER N   (LAYER: "strength,width" or "-"). Writes results/cube_LABEL_N.json."""
import json
import os
import sys
import numpy as np
import cube as q
from forms import rk4

label, bc, edge, family, layer, n = *sys.argv[1:6], int(sys.argv[6])
L, T = 6.0, 20.0
m, c = q.build(n, L, bc, family, edge, layer=None if layer == "-" else [float(v) for v in layer.split(",")])
cons, curl, k = q.observers(c, 4.0)
dt = c.h / 4
u = np.stack([q.quadrupole(c), q.pulse(c)], axis=1)
rms = lambda w: np.sqrt((w**2).sum(0) / k)
log = []


def look(t, v):
    b = curl @ v
    if 7.5 <= t <= 13:
        b[:, 0] -= curl @ q.free_wave(c, u[:, 0], t)
    log.append([t, *rms(cons @ v), rms(b)[0], np.abs(v).max()])
    return not np.isfinite(log[-1][-1]) or log[-1][-1] > 1e8


rk4(m, u, dt, int(round(T / dt)), max(1, int(round(0.25 / dt))), look)
t, cw, cp, rw, top = np.array(log).T
sel = lambda a, lo: float(a[t >= lo].max())
res = dict(label=label, bc=bc, edge=edge, family=family, layer=layer, n=n, h=c.h, end=float(t[-1]), k2=float(cw.max()), k3=sel(rw, 8), k4=sel(cp, 12) if t[-1] >= 12 else None,
           curl_start=float(rw[0]), pulse_start=float(cp[0]), series=dict(t=list(t), wave_constraints=list(cw), pulse_constraints=list(cp), wave_curl_error=list(rw)))
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../results", f"cube_{label}_{n}.json"), "w"))
print({a: b for a, b in res.items() if a != "series"}, flush=True)
