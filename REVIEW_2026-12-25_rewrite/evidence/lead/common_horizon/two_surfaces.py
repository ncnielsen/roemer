"""Two Brill-Lindquist holes of mass 1/2 at z = +-d: the two common surfaces with zero expansion, by shooting from the axis with the exact conformal factor (no
grid, no spherical harmonics). Then a test that tells them apart: enlarge the surface by 1 % and look at the sign of its mean expansion.
usage: two_surfaces.py"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def psi_grad(rho, z, d):
    r1, r2 = np.hypot(rho, z - d), np.hypot(rho, z + d); psi = 1 + 0.25 / r1 + 0.25 / r2
    return psi, -0.25 * (rho / r1**3 + rho / r2**3) / psi, -0.25 * ((z - d) / r1**3 + (z + d) / r2**3) / psi
def shoot(z0, d, tol=1e-9):
    def f(s, y):
        rho, z, b, A = y; psi, gr, gz = psi_grad(rho, z, d); dn = np.sin(b) * gr + np.cos(b) * gz
        return [np.cos(b), -np.sin(b), (-np.sin(b) / rho if rho > 1e-9 else 2 * dn) - 4 * dn, 2 * np.pi * psi**4 * rho]
    psi, gr, gz = psi_grad(0.0, z0, d); k = -2 * gz; s0 = 1e-5
    hit = lambda s, y: y[1]; hit.terminal = True; hit.direction = -1
    axis = lambda s, y: y[0]; axis.terminal = True; axis.direction = -1
    o = solve_ivp(f, [s0, 12], [s0, z0 - k * s0**2 / 2, k * s0, np.pi * psi**4 * s0**2], method='DOP853', rtol=tol, atol=tol / 100, events=[hit, axis], max_step=0.02)
    return (np.nan, None) if len(o.t_events[0]) == 0 else (o.y_events[0][0][2] - np.pi / 2, o)
def mean_expansion(o, d, scale):
    rho, z, b, A = o.y; s = o.t; psi, gr, gz = psi_grad(rho, z, d); dn = np.sin(b) * gr + np.cos(b) * gz
    H = -4 * dn                                       # the flat mean curvature on the solution
    p2, g2r, g2z = psi_grad(scale * rho, scale * z, d); th = (H / scale + 4 * (np.sin(b) * g2r + np.cos(b) * g2z)) / p2**2
    w = p2**4 * rho; m = 0.5 * (s[1:] - s[:-1])
    return (m * ((th * w)[1:] + (th * w)[:-1])).sum() / (m * (w[1:] + w[:-1])).sum()
print('half separation | surface | r(pole) r(equator) | irreducible mass | mean expansion when enlarged by 1 %')
for d in (0.25, 0.30, 0.35, 0.37, 0.38, 0.383):
    zs = np.linspace(d + 0.01, 1.2, 400); v = [shoot(z, d, 1e-7)[0] for z in zs]; found = []
    for a, b, fa, fb in zip(zs, zs[1:], v, v[1:]):
        if np.isfinite(fa) and np.isfinite(fb) and fa * fb < 0 and abs(fa - fb) < 1:
            z = brentq(lambda z: shoot(z, d)[0], a, b, xtol=1e-12); g, o = shoot(z, d, 1e-11); found.append((z, o))
    for k, (z, o) in enumerate(found):
        re, area = o.y_events[0][0][0], 2 * o.y_events[0][0][3]
        print(f'{d:.3f} | {"outer" if k == len(found) - 1 else "inner"} | {z:.4f} {re:.4f} | {np.sqrt(area / 16 / np.pi):.5f} | {mean_expansion(o, d, 1.01):+.5f}')
