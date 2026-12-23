"""The model's own check: dT/dt = H/2 + div Z and dZ_i/dt = M_i + d_i T must follow from the discrete equations to 4th order, and the
quadrupole data must satisfy the constraints to 4th order (both away from the boundary)."""
import numpy as np
import cube as q
import sphere as s
from forms import assemble


def smooth(c, seed=3):
    rng = np.random.default_rng(seed)
    out = []
    for k in q.NAMES:
        p = q.parity(k)
        w = np.exp(-c.r**2 / 4) * rng.uniform(0.5, 1)
        for i in range(3):
            w = w * (c.x[i] if p[i] < 0 else 1 + rng.uniform(0, 0.3) * c.x[i]**2)
        out.append(w)
    u = np.array(out)
    for o in (10, 16):
        tr = (u[o] + u[o + 3] + u[o + 5]) / 3
        u[[o, o + 3, o + 5]] -= tr
    return u.ravel()


last = None
for n in (12, 24, 48):
    c = q.Cube(n, 6.0)
    rhs, H, M, Z = q.equations(c)
    u = smooth(c)
    sel = np.where(np.max(c.x, axis=0) < 4)[0]
    du = np.concatenate([assemble([rhs[k]], q.NAMES, c.npts) @ u for k in q.NAMES])
    ev = lambda form, v: assemble([form], q.NAMES, c.npts) @ v
    divZ = sum((c.grad(Z[i], q.vec_parity(i), i) for i in range(3)), q.Form())
    e = [np.abs(du.reshape(22, -1)[3] - ev(0.5 * H + divZ, u))[sel].max()]
    e += [np.abs(ev(Z[i], du) - ev(M[i] + c.d("T", i), u))[sel].max() for i in range(3)]
    w = q.quadrupole(c)
    e.append(max(np.abs(ev(M[i], w))[sel].max() for i in range(3)))
    print(n, " ".join(f"{v:.2e}" for v in e), "" if last is None else "orders " + " ".join(f"{np.log2(a / b):.2f}" for a, b in zip(last, e)))
    last = e
last = None
for n in (40, 80, 160):
    m, cm, ln = s.build(n, 8.0, "C1")
    x = ln.x
    u = np.array([np.exp(-x**2 / 4) * a * (x if s.PARITY[k] < 0 else (x**2 if k in "gA" else 1)) for a, k in zip((1, .7, .5, .9, .4, .8, .3, .6), s.NAMES)]).ravel()
    s.KO, keep = 0.0, s.KO
    m, cm, ln = s.build(n, 8.0, "C1")
    s.KO = keep
    H, M, T, Z = (cm @ u).reshape(4, -1)
    Hd, Md, Td, Zd = (cm @ (m @ u)).reshape(4, -1)
    sel = x < 5
    e = [np.abs(Td - 0.5 * H - (ln.d1[-1] @ Z + 2 * Z / x))[sel].max(), np.abs(Zd - M - ln.d1[1] @ T)[sel].max()]
    print("sphere", n, " ".join(f"{v:.2e}" for v in e), "" if last is None else "orders " + " ".join(f"{np.log2(a / b):.2f}" for a, b in zip(last, e)))
    last = e
