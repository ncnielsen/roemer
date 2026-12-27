#!/usr/bin/env python3
"""factor.py RESULTS OLD NEW: the first difference between 6cbeb206 and later versions is the opacity of nu_e in the transparent
gas. Its factor Y_np (Ruffert et al. 1996, A13) read back from both versions, and the integral behind A13,
Y_np = (1/n_B) * 2/(2 pi hbar)^3 * int f_n (1 - f_p) d^3p, for an ideal gas of the cell's neutrons and protons; NR_EOS_TABLE: the
table's own Q = mu_n - mu_p - T ln(X_n/X_p) in thin hot matter (does mu_p hold -Q?)."""
import os, sys
import numpy as np
import h5py
from scipy.integrate import quad
from scipy.optimize import brentq

R, OLD, NEW = sys.argv[1:4]
f = h5py.File(os.environ["NR_EOS_TABLE"])
i, j, k = np.argmin(abs(f["logrho"][:] - 7)), np.argmin(abs(f["logtemp"][:] - 1)), np.argmin(abs(f["ye"][:] - 0.3))
T = 10 ** f["logtemp"][j]
print("Q in the table (MeV):", f["mu_n"][k, j, i] - f["mu_p"][k, j, i] - T * np.log(f["Xn"][k, j, i] / f["Xp"][k, j, i]))


def get(v, g, q, n):
    return np.fromfile(f"{R}/{v}/g{g}_{q}.f64", "<f8").reshape(-1, n)


HC, MN, NA, RHO, LU = 1.23984198e-10, 938.91875434, 6.02214076e23, 6.17582e17, 1.476625e5
F = lambda n, z: quad(lambda x: x**n / (np.exp(min(x - z, 700)) + 1), 0, max(z, 0) + 60, limit=200, points=[max(z, 0)] if z > 0 else None)[0]
eta = lambda n, T: brentq(lambda z: 4 * np.pi / HC**3 * (2 * MN * T) ** 1.5 * F(0.5, z) / n - 1, -60, 200)
fd = lambda e, z: 1 / (np.exp(min(e - z, 700)) + 1)
for g in (1, 2):
    a, b = (get(v, g, "e1_kappa_free", 6) for v in (OLD, NEW))
    w, q, ye, lt, c = get(NEW, g, "d0_where", 4), get(NEW, g, "d2_hot_prim", 5), get(NEW, g, "d2_hot_ye", 1)[:, 0], get(NEW, g, "d2_hot_lnT", 1)[:, 0], get(NEW, g, "d3_composition", 5)
    r = np.sqrt((w[:, :3] ** 2).sum(1))
    rel = b[:, 0] / a[:, 0] - 1
    d = np.where((a != b).any(1))[0]
    print(f"{g} level(s): {len(d)} cells differ, r = {r[d].min():.3f} to {r[d].max():.3f}; nu_e antineutrinos and nu_x differ in {(a[:, 1] != b[:, 1]).sum()} and {(a[:, 2] != b[:, 2]).sum()}")
    for p in (d[np.argsort(-rel[d])][0], d[np.argmin(abs(r[d] - 6.7))], d[np.argmin(abs(r[d] - 6.5))]):
        T, Y = np.exp(lt[p]), ye[p]
        rho = q[p, 0] * RHO
        base = 1.76e-44 * NA / 0.51099895**2 * rho * T * T * (1 + 3 * 1.25**2) / 4 * F(4, 0) / F(2, 0) * LU
        block = 1 / (1 + np.exp(c[p, 0] / T - F(5, 0) / F(4, 0)))
        y = [(v[p, 0] - v[p, 2]) / (base * block) for v in (a, b)]
        nb = rho * NA
        zn, zp = eta(nb * (1 - Y), T), eta(nb * Y, T)
        exact = 4 * np.pi / HC**3 * (2 * MN * T) ** 1.5 / nb * quad(lambda e: np.sqrt(e) * fd(e, zn) * (1 - fd(e, zp)), 0, max(zn, 0) + 60, limit=300)[0]
        print(f"  r = {r[p]:.3f}, rho = {rho:.3e} g/cm^3, T = {T:.2f}, Ye = {Y:.4f}: kappa(nu_e) {a[p, 0]:.5e} -> {b[p, 0]:.5e}; Y_np {y[0]:.4f} -> {y[1]:.4f}, integral {exact:.4f}")
