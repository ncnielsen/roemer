#!/usr/bin/env python3
"""Transport S of ../PLAN.md, section 3: slab.py TABLE.h5 HOT_STAR_FOLDER H_PHASE [HALVED]   or: slab.py check
L at infinity (1e52 erg/s) of nu_e, anti-nu_e and four nu_x through the star's outer part as a flat layer with the leakage's opacities."""
import sys
import numpy as np

mu, wm = np.polynomial.legendre.leggauss(8); mu, wm = (mu + 1) / 2, wm / 2


def layer(dtau, B, eps):
    """dtau, B, eps of the cells, inside to outside, first index; other axes: energies. Flux at the outer face, over 2 pi: integral of mu I. Source even in each cell."""
    e = np.exp(-dtau[None] / mu[:, None, None]); one = -np.expm1(-dtau[None] / mu[:, None, None]); n = len(B)
    mean = 1 - one * mu[:, None, None] / np.maximum(dtau[None], 1e-300)     # share of the cell's source that stays in the cell on the average
    self_ = 2 * (wm[:, None, None] * mean).sum(0) / 2                       # what a cell's source adds to its own J
    J = B.copy(); first = None
    for it in range(20000):
        S = eps * B + (1 - eps) * J
        up, dn = np.zeros((8,) + B.shape[1:]) + B[0], np.zeros((8,) + B.shape[1:]); New = np.zeros_like(B)
        for i in range(n):
            avg = S[i] + (up - S[i]) * one[:, i] * mu[:, None] / np.maximum(dtau[i], 1e-300); up = S[i] + (up - S[i]) * e[:, i]; New[i] += (wm[:, None] * avg).sum(0) / 2
        out = (wm[:, None] * mu[:, None] * up).sum(0)
        for i in range(n - 1, -1, -1):
            avg = S[i] + (dn - S[i]) * one[:, i] * mu[:, None] / np.maximum(dtau[i], 1e-300); dn = S[i] + (dn - S[i]) * e[:, i]; New[i] += (wm[:, None] * avg).sum(0) / 2
        step = (New - J) / (1 - (1 - eps) * self_); J = J + step              # the cell's own share solved at once
        if np.max(np.abs(step) / np.maximum(J, 1e-300)) < 1e-7: break
    return out, up, it


def check():
    for eps in (1.0, 0.5, 0.1, 0.01):
        d = np.concatenate([np.full(200, 0.25), np.geomspace(.25, 1e-3, 80)])[:, None]; F, I, it = layer(d, np.ones_like(d), np.full_like(d, eps))
        x, w = np.polynomial.legendre.leggauss(64); x, w = (x + 1) / 2, w / 2; H = np.ones(64)     # Chandrasekhar: 1/H = sqrt(eps) + (1-eps)/2 int x' H/(x+x')
        for _ in range(3000): H = 1 / (np.sqrt(eps) + (1 - eps) / 2 * (w * x * H / (x[:, None] + x)).sum(1))
        exact = np.sqrt(eps) * (w * x * H).sum(); print(f"eps = {eps}: flux over 2 pi {F[0]:.5f}, exact {exact:.5f}, off by {F[0] / exact - 1:+.2%} ({it} rounds)")


if sys.argv[1] == "check":
    check(); sys.exit()
import h5py
from scipy.interpolate import RegularGridInterpolator
K = 1.602176634e-6; HC = 1.23984172e-10; CL = 2.99792458e10; LEN = 147662.5; NA = 6.02214076e23
f = h5py.File(sys.argv[1]); g = [f[k][:] for k in ("ye", "logtemp", "logrho")]; at = lambda k, q: RegularGridInterpolator(g, f[k][:])(q)
F_, n = sys.argv[2], sys.argv[3]
s = np.loadtxt(f"{F_}/star/{n}.txt", skiprows=1); r = np.loadtxt(f"{F_}/roemer/{n}.txt"); m = (s[:, 3] > 1e6) & (s[:, 2] > 7.0); s, r = s[m], r[:len(m)][m]
q = np.stack([s[:, 5], np.log10(s[:, 4]), np.log10(s[:, 3])], 1); T = s[:, 4]; nb = s[:, 3] * NA
eta = (at("mu_e", q) - at("muhat", q)) / T
x = np.geomspace(0.05, 45, 60); lnw = np.gradient(np.log(x))                 # energies at infinity in units of 10 MeV alpha(edge)
fermi = lambda k, y: (lambda z: (z ** k / (np.exp(z - np.asarray(y)[..., None]) + 1)).sum(-1) * (z[1] - z[0]))(np.linspace(1e-3, 80, 8000))
aedge = s[-1, 6]; E = 10 * aedge * x[None] / s[:, 6][:, None]                # local energy, MeV
ds = (s[:, 1] - s[:, 0]) * s[:, 7]
sig = 1.76e-44 / 0.510998950 ** 2; ga2 = 1.25 ** 2; Yp, Yn = s[:, 5], 1 - s[:, 5]
hbar = HC / 2 / np.pi; deg = lambda Y: (hbar ** 2 / 2 / 939 * (3 * np.pi ** 2 * nb * Y) ** (2 / 3)) / T; bl = lambda Y: Y / (1 + 2 / 3 * np.maximum(deg(Y), 0))
scat = sig * nb * ((1 + 5 * ga2) / 24 * bl(Yn) + (4 * (0.5 + 2 * 0.23 - 1) ** 2 + 5 * ga2) / 24 * bl(Yp)) * LEN   # over E^2, per unit length
fine = len(sys.argv) > 4; res = []
for j, (e0, w) in enumerate(((eta, 1), (-eta, 1), (0 * eta, 4))):
    loc = e0 * (1 - np.exp(-r[:, 19 + j])); tot = r[:, 25 + j] / (T ** 2 * fermi(5, loc) / fermi(3, loc))
    B = CL * K * E ** 3 / HC ** 3 / (np.exp(np.minimum(E / T[:, None] - e0[:, None], 700)) + 1)                                  # intensity per MeV
    if j < 2: ka = np.maximum(tot - scat, 0.02 * tot)[:, None] * E ** 2; ks = np.minimum(scat, .98 * tot)[:, None] * E ** 2
    else: ka = (r[:, 10 + j] * K / (4 * np.pi * w * CL * K * T ** 4 * fermi(3, 0 * T) / HC ** 3) * LEN)[:, None] * np.ones_like(E); ks = tot[:, None] * E ** 2
    k = ka + ks; dt = k * ds[:, None]; eps = ka / k
    if fine: dt, B, eps = (np.repeat(a, 2, 0) for a in (dt / 2, B, eps))
    tau = dt[::-1].cumsum(0)[::-1]; out = np.zeros(60); rounds = 0
    top = np.maximum(1, (tau * np.sqrt(3 * eps) > 14).sum(0))                                    # start where 14 thermalisation lengths lie above
    for a in range(0, 60, 6): c = min(top[a:a + 6]) - 1; o, _, it = layer(dt[c:, a:a + 6], B[c:, a:a + 6], eps[c:, a:a + 6]); out[a:a + 6] = o; rounds = max(rounds, it)
    R = s[-1, 1] * LEN; flux = 2 * np.pi * (out * E[-1] * lnw).sum() * w; L = 4 * np.pi * R ** 2 * aedge ** 2 * flux / 1e52
    black = 4 * np.pi * R ** 2 * aedge ** 2 * np.pi * CL * K * 1e4 * w * fermi(3, e0) / HC ** 3 / 1e52; ph = np.interp(-2 / 3, -r[:, 19 + j], np.arange(len(s))).astype(int)
    mean = (out * E[-1] * lnw).sum() / (out * lnw).sum() * aedge
    res.append(L); print(f"{n}{' halved' if fine else ''} {('nu_e', 'anti-nu_e', 'nu_x (4)')[j]}: L = {L:.3f}, mean energy at infinity {mean:.1f} MeV, black body there {black[ph]:.2f} at eta = {e0[ph]:.2f}, log rho = {np.log10(s[ph, 3]):.2f}; absorption share at the edge of the light {np.median(eps[min(2 * ph if fine else ph, len(eps) - 1)]):.2f}; {rounds} rounds")
