#!/usr/bin/env python3
"""The Toolkit's runs in the plan's quantities (../PLAN.md, section 5): read.py RUN_FOLDER [OUT.txt]
Per output: t, H_rms in 1.5 < r < 2.4 on level 6 of nine from that level's metric and curvature by 4th-order differences, as Roemer does; the same from the program's own H (which on that level is brought down from the finer ones); M_irr (AHFinderDirect), J of the horizon by J = 1/(8 pi) oint K_ij phi^i s^j dA with phi the rotation about z, mean lapse on the horizon, mean lapse at r = 2, and the part of H that is odd in z over H (rms). Fields from the level of spacing 0.048 (0.032)."""
import glob, os, re, sys
import h5py, numpy as np
from scipy.ndimage import map_coordinates

F = sys.argv[1]


class Whole:
    """a field of a run with the mirror symmetry about z = 0, both halves of it"""
    def __init__(self, d, odd):
        o, h = d.attrs["origin"], d.attrs["delta"][2]; k = int(round(-o[2] / h)); a = d[k:]; self.a = np.concatenate([(-1 if odd else 1) * a[:0:-1], a]); self.attrs = dict(d.attrs); self.attrs["origin"] = np.array([o[0], o[1], -(len(a) - 1) * h])

    def __getitem__(self, i): return self.a[i]


def sets(v):
    f = h5py.File(f"{F}/{v}.h5"); D = {}
    for k in f:
        m = re.search(r"it=(\d+) tl=0(?: m=0)? rl=(\d+)", k)
        if m: q = f[k]; o, h, n = q.attrs["origin"][2], q.attrs["delta"][2], q.shape[0]; D[int(m[1]), int(m[2])] = Whole(q, v[1:] in ("xz", "yz")) if abs(o) < (n - 1) * h / 4 else q
    return D


V = {v: sets(v) for v in ("H", "alp", "gxx", "gxy", "gxz", "gyy", "gyz", "gzz", "kxx", "kxy", "kxz", "kyy", "kyz", "kzz")}
grid = lambda d: (d.attrs["origin"], d.attrs["delta"][0])
irr = {}
for l in open(glob.glob(F + "/BH_diagnostics.ah1.gp")[0]):
    if not l.startswith("#"): q = l.split(); irr[int(q[0])] = float(q[26])


def hamiltonian(it, rl):
    ix, h = "xyz", grid(V["gxx"][it, rl])[1]; get = lambda c: np.array([[V[c + "".join(sorted(a + b))][it, rl][()] for b in ix] for a in ix]); g, K = get("g"), get("k"); R = lambda a, i, n: np.roll(a, -n, a.ndim - 1 - i)
    D = lambda a, i: (8 * (R(a, i, 1) - R(a, i, -1)) - (R(a, i, 2) - R(a, i, -2))) / 12 / h
    DD = lambda a, i, j: D(D(a, i), j) if i != j else (-(R(a, i, 2) + R(a, i, -2)) + 16 * (R(a, i, 1) + R(a, i, -1)) - 30 * a) / 12 / h / h
    e = lambda s, *a: np.einsum(s, *a, optimize=True); gi = np.moveaxis(np.linalg.inv(np.moveaxis(g, (0, 1), (-2, -1))), (-2, -1), (0, 1)); d = np.array([D(g, k) for k in range(3)])
    C = np.array([[[(d[j, i, k] + d[k, i, j] - d[i, j, k]) / 2 for k in range(3)] for j in range(3)] for i in range(3)]); U = e("li...,ijk...->ljk...", gi, C); dd = np.array([[DD(g, a, b) for b in range(3)] for a in range(3)])
    ricci = e("ik...,jl...,jkil...->...", gi, gi, dd) - e("jl...,ik...,jlik...->...", gi, gi, dd) + e("ik...,jl...,mjk...,mil...->...", gi, gi, C, U) - e("i...,i...->...", e("jk...,ijk...->i...", gi, C), e("jk...,ijk...->i...", gi, U))
    return ricci + e("ij...,ij...->...", gi, K) ** 2 - e("ik...,jl...,ij...,kl...->...", gi, gi, K, K)


def at(d, X, order=5):
    o, h = grid(d); return map_coordinates(d[()], [(X[2] - o[2]) / h, (X[1] - o[1]) / h, (X[0] - o[0]) / h], order=order, mode="nearest")


def horizon(it):
    """shape r(theta) of a surface even in z and the same about the axis: Legendre fit to the finder's points"""
    P = np.array([[float(q) for q in l.split()] for l in open(f"{F}/h.t{it}.ah1.gp") if l.strip() and l[0] != "#"]); x = P[:, 3:6]; x = np.concatenate([x, x * [1, 1, -1]]) if x[:, 2].min() > -1e-6 else x; r = np.sqrt((x ** 2).sum(1)); return np.polynomial.legendre.Legendre.fit(x[:, 2] / r, r, 10, domain=[-1, 1])


rows = []; mu, w = np.polynomial.legendre.leggauss(32); ph = np.arange(32) * 2 * np.pi / 32; MU, PH = np.meshgrid(mu, ph, indexing="ij"); S = np.sqrt(1 - MU ** 2); N = np.stack([S * np.cos(PH), S * np.sin(PH), MU])
for it, rl in sorted(V["H"]):
    if rl != 5: continue
    d = V["H"][it, 5]; o, h = grid(d); H = hamiltonian(it, 5); own = d[()]; z, y, x = np.meshgrid(*[o[a] + h * np.arange(H.shape[2 - a]) for a in (2, 1, 0)], indexing="ij"); r = np.sqrt(x * x + y * y + z * z); m = (r > 1.5) & (r <= 2.4)
    odd = (H - H[::-1])[m] / 2; rms = lambda a: np.sqrt(np.mean(a ** 2)); row = [d.attrs["time"], rms(H[m]), rms(own[m]), irr.get(it, np.nan)]
    if it in irr and os.path.exists(f"{F}/h.t{it}.ah1.gp"):
        s = horizon(it); R, dR = s(MU), s.deriv()(MU) * -S; X = R * N; e = lambda v: at(V[v][it, 7], X)      # dR = dr/dtheta
        th = np.stack([MU * np.cos(PH), MU * np.sin(PH), -S]); g = np.array([[e("g" + "".join(sorted(a + b))) for b in "xyz"] for a in "xyz"]); k = np.array([[e("k" + "".join(sorted(a + b))) for b in "xyz"] for a in "xyz"])
        n = N - dR / R * th; gi = np.moveaxis(np.linalg.inv(np.moveaxis(g, (0, 1), (-2, -1))), (-2, -1), (0, 1)); nu = np.einsum("ij...,j...->i...", gi, n); norm = np.sqrt((nu * n).sum(0)); su = nu / norm
        phi = np.stack([-X[1], X[0], 0 * X[0]]); T = dR * N + R * th; q = lambda a, b: np.einsum("ij...,i...,j...->...", g, a, b); dA = np.sqrt(q(T, T) * q(phi, phi) - q(T, phi) ** 2) / S; W = w[:, None] * 2 * np.pi / 32
        area = (dA * W).sum(); row += [(np.einsum("ij...,i...,j...->...", k, phi, su) * dA * W).sum() / 8 / np.pi, (e("alp") * dA * W).sum() / area, (at(V["alp"][it, 5], 2 * N) * W).sum() / 4 / np.pi, rms(odd) / rms(H[m]), np.sqrt(area / 16 / np.pi)]
    else: row += [np.nan] * 5
    rows.append(row)
head = "t H_rms H_rms_own M_irr J lapse_on_horizon lapse_at_2 H_odd_share M_irr_own_integral"
np.savetxt(sys.argv[2] if len(sys.argv) > 2 else sys.stdout, np.array(rows), fmt="%.9g", header=head)
