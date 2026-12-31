"""What grows in a noise scan, and where: the traces of the conformal metric and of A, and at the end the fields and the places. The scan of scan.py (same noise), looked at in parts.
Usage: trace.py N BC EDGE FAMILY T_IN_L [KAPPA1]. Written after L1 had been judged; it judges nothing."""
import sys
import numpy as np
import cube as q
from forms import rk4
n, bc, edge, fam, tl = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5])
L = 6.0
m, c = q.build(n, L, bc, fam, edge, kappa1=float(sys.argv[6]) if len(sys.argv) > 6 else 0.0)
u = np.random.default_rng(1).uniform(-1, 1, (22, c.npts))
for o in (10, 16):
    u[[o, o + 3, o + 5]] -= (u[o] + u[o + 3] + u[o + 5]) / 3
H, A = ([q.NAMES.index(p + k) for k in ("00", "11", "22")] for p in ("h", "A"))
dt = c.h / 4
print("t/L, largest: any field, trace of h over 3, trace of A over 3, any field without the two traces")


def look(t, v):
    w = v.reshape(22, -1).copy()
    h, a = w[H].mean(0), w[A].mean(0)
    top = np.abs(w).max()
    w[H] -= h
    w[A] -= a
    if abs(t / L / 10 - round(t / L / 10)) * 10 < 0.5:
        print(f"{t / L:6.1f} {top:.3e} {np.abs(h).max():.3e} {np.abs(a).max():.3e} {np.abs(w).max():.3e}", flush=True)
    return top > 1e8


u = rk4(m, u.ravel(), dt, int(round(tl * L / dt)), max(1, int(L / dt)), look)
v = np.abs(u.reshape(22, n, n, n))
for k in np.argsort(-v.reshape(22, -1).max(1))[:8]:
    print(q.NAMES[k], f"{v[k].max():.3e} at", tuple(int(i) for i in np.unravel_index(v[k].argmax(), v[k].shape)), f"mean of the field {u.reshape(22, -1)[k].mean():+.2e}")
faces = (np.indices((n, n, n)) == n - 1).sum(0)
for k in range(4):
    print("points on", k, "faces: rms", f"{np.sqrt((v[:, faces == k]**2).mean()):.3e}")
