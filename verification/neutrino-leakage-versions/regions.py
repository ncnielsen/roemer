#!/usr/bin/env python3
"""regions.py RESULTS OLD NEW: the first quantity that differs (the conserved density D of the two-level grid) cell by cell, its
value by an own integration of the star from the table (NR_EOS_TABLE; h5py, scipy), and which cells the luminosity comes from."""
import os, sys
import numpy as np
import h5py
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

R, OLD, NEW = sys.argv[1:4]
W = dict(d0_where=4, d1_cold_prim=5, d1_cold_cons=5, d1_cold_metric=8, i1_emission=6, i2_volume_counted=1)
RHO = 6.17582e17  # g/cm^3 per unit of density (G = c = M_sun = 1)


def get(v, g, q):
    return np.fromfile(f"{R}/{v}/g{g}_{q}.f64", "<f8").reshape(-1, W[q])


def star(rho_c):
    """The cold star in beta-equilibrium: rho and sqrt(gamma) against the isotropic radius, from the table alone."""
    f = h5py.File(os.environ["NR_EOS_TABLE"])
    c2, lr, lt, ye = 2.99792458e10**2, f["logrho"][:], f["logtemp"][:], f["ye"][:]
    j = int(np.searchsorted(lt, -2.0)) - 1
    j, w = max(j, 0), 0.0 if lt[0] >= -2.0 else (-2.0 - lt[max(j, 0)]) / (lt[max(j, 0) + 1] - lt[max(j, 0)])
    cold = lambda k: (1 - w) * f[k][:, j, :] + w * f[k][:, j + 1, :]
    mu, lp, le, shift = cold("mu_e") - cold("muhat"), cold("logpress"), cold("logenergy"), f["energy_shift"][0]
    P, E = [], []
    for i in range(len(lr)):
        m = mu[:, i]
        s = np.where((m[:-1] < 0) & (m[1:] >= 0))[0]
        y = ye[np.argmin(abs(m))] if len(s) == 0 else ye[s[0]] - m[s[0]] * (ye[s[0] + 1] - ye[s[0]]) / (m[s[0] + 1] - m[s[0]])
        P.append(np.interp(y, ye, lp[:, i]))
        E.append((10 ** np.interp(y, ye, le[:, i]) - shift) / c2)
    P, E = np.array(P), np.array(E)
    p_of = lambda x: 10 ** np.interp(x, lr, P) / (RHO * c2)
    keep = np.concatenate(([True], np.diff(np.maximum.accumulate(P)) > 0))
    x_of = lambda p: np.interp(np.log10(p * RHO * c2), P[keep], lr[keep])

    def rhs(r, s):
        p, m, nu, lnb = s
        x = x_of(max(p, 1e-60))
        e = 10**x / RHO * (1 + np.interp(x, lr, E))
        dnu = (m + 4 * np.pi * r**3 * p) / (r * (r - 2 * m))
        return [-(e + p) * dnu, 4 * np.pi * r * r * e, dnu, (1 / np.sqrt(1 - 2 * m / r) - 1) / r]  # lnb = ln(rbar/r)

    stop = lambda r, s: s[0] - p_of(np.log10(1e6))
    stop.terminal = True
    s = solve_ivp(rhs, (1e-6, 30), [p_of(np.log10(rho_c)), 0, 0, 0], events=stop, rtol=1e-10, atol=1e-18, max_step=0.01)
    r, m = s.t[-1], s.y[1][-1]
    rbar = s.t * np.exp(s.y[3])
    rbar *= 0.5 * (r - m + np.sqrt(r * (r - 2 * m))) / rbar[-1]
    return m, r, rbar, 10 ** x_of(s.y[0]) / RHO, (s.t / rbar) ** 6


m, r, rbar, rho, det = star(8e14)
print(f"own star: M = {m:.5f}, R = {r:.4f}, isotropic {rbar[-1]:.4f}; the program's: {np.fromfile(R + '/' + NEW + '/b1_tov_mass_radius.f64')}")
wh, old, new = get(NEW, 2, "d0_where"), get(OLD, 2, "d1_cold_cons"), get(NEW, 2, "d1_cold_cons")
vol, one = get(NEW, 2, "i2_volume_counted")[:, 0], get(NEW, 1, "d1_cold_cons")
rad, box = np.sqrt((wh[:, :3] ** 2).sum(1)), abs(wh[:, :3]).max(1)
d = (old[:, 0] != new[:, 0])
c = d & (vol > 0)
print(f"cells whose D differs: {d.sum()}, all with h = {set(wh[d, 3])}; {c.sum()} of them counted (outside the fine box), {(d & ~c).sum()} under it")
print(f"  counted: r = {rad[c].min():.3f} to {rad[c].max():.3f}; tau/D of the right state {(new[c, 4] / new[c, 0]).min():.5f} to {(new[c, 4] / new[c, 0]).max():.5f}")
own = np.interp(rad, rbar, rho * np.sqrt(det), right=0)
first = np.where(c)[0]
first = first[np.unique(rad[first].round(9), return_index=True)[1]]
print("  r, D old, D new, D one level, D own integration")
for i in first:
    print(f"  {rad[i]:.4f} {old[i, 0]:.4e} {new[i, 0]:.4e} {one[i, 0]:.4e} {own[i]:.4e}")
print("  new against the one-level grid, largest relative difference:", np.abs(new[c, 0] / one[np.where(c)[0], 0] - 1).max())
for v in (OLD, NEW):
    for g in (1, 2):
        w, e, vo = get(v, g, "d0_where"), get(v, g, "i1_emission"), get(v, g, "i2_volume_counted")
        D = get(v, g, "d1_cold_cons")[:, :1]
        b = abs(w[:, :3]).max(1) > 5.4
        a = [(e[k] * vo[k]).sum(0)[:3] for k in (~b, b)]
        print(f"{v} {g} level(s): L under the fine box's cells {a[0]}, outside {a[1]} erg/s; rest mass {(D * vo).sum():.6f}, outside {(D * vo)[b].sum():.6f}")
