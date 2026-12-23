"""Where a growing mode sits. Usage: where.py N BC EDGE FAMILY T_IN_L"""
import sys
import numpy as np
import cube as q
from forms import rk4
n, bc, edge, fam, tl = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5])
m, c = q.build(n, 6.0, bc, fam, edge)
u = np.random.default_rng(1).uniform(-1, 1, 22 * c.npts)
dt = c.h / 4
u = rk4(m, u, dt, int(tl * 6 / dt), 5, lambda t, v: np.abs(v).max() > 1e9)
v = np.abs(u.reshape(22, n, n, n))
top = v.max()
print("rate*h", round(float(u @ (m @ u) / (u @ u)) * c.h, 3))
for k in np.argsort(-v.reshape(22, -1).max(1))[:8]:
    print(q.NAMES[k], f"{v[k].max() / top:.3f}", "at", np.unravel_index(v[k].argmax(), v[k].shape))
on = np.indices((n, n, n)) == n - 1
f = on.sum(0)
for k in range(4):
    print("points on", k, "faces: rms", f"{np.sqrt((v[:, f == k]**2).mean()) / top:.4f}")
