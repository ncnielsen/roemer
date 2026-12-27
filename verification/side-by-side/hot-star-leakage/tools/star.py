#!/usr/bin/env python3
"""The hot star of ../PLAN.md, cell by cell: star.py TABLE.h5 FOLDER [HALVINGS]. One file per grid, named H_PHASE.txt; per cell: inner face, outer face, centre (areal, G = c = M_sun = 1), density (g/cm^3), T (MeV), Y_e, lapse, sqrt(g_rr).
The first line: the number of cells, of which the last four stand for the empty outside (5000 g/cm^3, 0.1 MeV: GR1D stops at 10^4 and looks one cell into it)."""
import os, sys
import h5py, numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator

RHO, C2, EDGE = 6.17582e17, 2.99792458e10 ** 2, 1e10
f = h5py.File(sys.argv[1]); lr, lt, ye = f["logrho"][:], f["logtemp"][:], f["ye"][:]
j = max(int(np.searchsorted(lt, -2.0)) - 1, 0); w = max(0.0, (-2.0 - lt[j]) / (lt[j + 1] - lt[j]))
cold = lambda k: (1 - w) * f[k][:, j, :] + w * f[k][:, j + 1, :]
mu, lp, le = cold("mu_e") - cold("muhat"), cold("logpress"), cold("logenergy")
Y, P, E = [], [], []
for i in range(len(lr)):
    m = mu[:, i]; s = np.where((m[:-1] < 0) & (m[1:] >= 0))[0]
    y = ye[np.argmin(abs(m))] if len(s) == 0 else ye[s[0]] - m[s[0]] * (ye[s[0] + 1] - ye[s[0]]) / (m[s[0] + 1] - m[s[0]])
    Y.append(y); P.append(np.interp(y, ye, lp[:, i])); E.append((10 ** np.interp(y, ye, le[:, i]) - f["energy_shift"][0]) / C2)
Y, P, E = map(np.array, (Y, P, E))
p_of = lambda x: 10 ** np.interp(x, lr, P) / (RHO * C2)
keep = np.concatenate(([True], np.diff(np.maximum.accumulate(P)) > 0)); x_of = lambda p: np.interp(np.log10(p * RHO * C2), P[keep], lr[keep])


def rhs(r, s):
    p, m, nu = s; x = x_of(max(p, 1e-60)); e = 10 ** x / RHO * (1 + np.interp(x, lr, E)); d = (m + 4 * np.pi * r ** 3 * p) / (r * (r - 2 * m))
    return [-(e + p) * d, 4 * np.pi * r * r * e, d]


stop = lambda r, s: s[0] - p_of(4.5); stop.terminal = True
s = solve_ivp(rhs, (1e-6, 30), [p_of(np.log10(8e14)), 0, 0], events=stop, rtol=1e-11, atol=1e-20, max_step=0.002)
r, x, m = s.t, np.array([x_of(p) for p in s.y[0]]), s.y[1]; nu = s.y[2] - s.y[2][-1] + 0.5 * np.log(1 - 2 * m[-1] / r[-1])
edge = float(np.interp(-np.log10(EDGE), -x, r))
print(f"M = {m[-1]:.5f}, R = {r[-1]:.4f}, edge of the hot matter at {edge:.5f} (areal), lapse there {np.exp(np.interp(edge, r, nu)):.4f}; 10^12, 10^11 at " + ", ".join(f"{np.interp(-q, -x, r):.4f}" for q in (12, 11)))
os.makedirs(sys.argv[2], exist_ok=True)
for n in range(int(sys.argv[3]) if len(sys.argv) > 3 else 8):
    h0 = 0.6 / 2 ** n; k = round(edge / h0)
    for q in range(8):
        h = edge / (k + q / 8); i = np.arange(k + 1 + 4); a, b = i * h, (i + 1) * h; c = (a + b) / 2
        X = np.interp(c, r, x); rho = np.where(c < edge, 10 ** X, 5e3); mm = np.interp(c, r, m)
        rows = np.stack([a, b, c, rho, np.where(c < edge, 10.0, 0.1), np.interp(X, lr, Y), np.exp(np.interp(c, r, nu)), 1 / np.sqrt(1 - 2 * mm / c)], 1)
        np.savetxt(f"{sys.argv[2]}/{h0:.6f}_{q}.txt", rows, fmt="%.16e", header=str(len(rows)), comments="")
