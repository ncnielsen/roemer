"""Seen after the rules of ../../PEAKS.md: how the slowest mode of radial.py depends on the edge's distance and the damping, and what it is made of"""
import numpy as np, radial as R
def show(w): return "; ".join(f"growth {x.real:+.5f}" + (f" (e in {1 / x.real:.0f}M)") + (f" period {2 * np.pi / x.imag:.0f}M" if x.imag > 1e-9 else " no swing") for x in w if abs(x) > 1e-7)
for e in ("held", "incoming"):
    for out in (24., 30., 32., 37., 48.):
        R.ROUT = out; print(f"edge {e} at {out:g}M, gamma0 = 1:", show(R.Model(.25, e, True, R.ONE).modes(3)), flush=True)
    R.ROUT = 32.
    for g in (0., .1, .3, 3.): print(f"edge {e} at 32M, gamma0 = {g}:", show(R.Model(.25, e, True, lambda r: g + 0 * r).modes(3)), flush=True)
    for gn, g in (("1", R.ONE), ("its profile", R.OWN)):
        m = R.Model(.25, e, True, g); k = np.flatnonzero(np.abs(m.L).sum(1) > 0); w, v = np.linalg.eig(m.L[np.ix_(k, k)]); i = np.argmax(w.real); u = np.zeros(8 * m.n, complex); u[k] = v[:, i]; u = u.reshape(8, m.n)
        u /= np.abs(u[:4]).max(); D = np.gradient(np.eye(m.n), m.h, axis=0); r = m.r; H = R.source(r); f = R.hole(r)
        def C(s):
            x = f + 1e-6 * s[:4]; d = np.gradient(x, m.h, axis=1); d0 = np.gradient(f, m.h, axis=1); o = 0 * f
            a = R.point(np.concatenate([x, d, o, 1e-6 * s[4:], o]), r, 0 * r, H, (0 * r, 0 * r))[1]; b = R.point(np.concatenate([f, d0, o, o, o]), r, 0 * r, H, (0 * r, 0 * r))[1]; return (a - b)[:, :2] / 1e-6
        c = np.hypot(np.linalg.norm(C(u.real), axis=1), np.linalg.norm(C(u.imag), axis=1)); d = np.sqrt((np.abs(np.gradient(u[:4], m.h, axis=1)) ** 2).sum(0)); q = (r > 2.1) & (r < 30)
        W = r[q] ** 2; print(f"edge {e}, gamma0 {gn}: mode {w[i]:.5f}; |C| over |dg| {np.sqrt((W * c[q] ** 2).sum() / (W * d[q] ** 2).sum()):.2f}; |g_tt|, |g_tx|, |g_xx|, |g_yy| at 3, 6, 12, 24M:", [np.round(np.abs(u[:4, np.argmin(abs(r - x))]), 2).tolist() for x in (3, 6, 12, 24)], flush=True)
for gn, g in (("1", R.ONE), ("its profile", R.OWN)): print(f"edge incoming at 32M, h = 0.1, gamma0 {gn}:", show(R.Model(.1, "incoming", True, g).modes(3)), flush=True)
