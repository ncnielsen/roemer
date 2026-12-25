#!/usr/bin/env python3
"""The candidates for the balance, over the three stages of one step (PLAN.md): python3 look_stages.py PROGRAM THEIRS.all WORK
A copy of our own equations for the fluid in Python (MC, HLLE, conformally flat metric, no shift, K_ij = 0), the metric held still."""
import sys

import numpy as np

import star_steps as s

PROGRAM, THEIRS, WORK = sys.argv[1:4]
GAMMA, NG, ATM = 2.00001, 4, 1e-10
G1 = GAMMA - 1


def pad(f, sign=(1, 1, 1)):
    """mirrored below, the last value repeated above (only the box is used)"""
    for a in range(3):
        f = np.moveaxis(f, a, 0)
        f = np.moveaxis(np.concatenate([sign[a] * f[:NG][::-1], f, np.repeat(f[-1:], NG, 0)]), 0, a)
    return f


VEC = [tuple(-1 if a == i else 1 for a in range(3)) for i in range(3)]


def recover(u, psi4, thin):
    """rho, v^i, p from D, S_i, tau (times sqrt gamma), our reset"""
    sg = psi4**1.5
    d, sx, tau = u[0] / sg, u[1:4] / sg, u[4] / sg
    s2 = (sx**2).sum(0) / psi4
    p = np.maximum(G1 * tau, 1e-16)
    for _ in range(40):
        e = tau + d + p
        w = 1 / np.sqrt(1 - s2 / e**2)
        p = np.maximum(G1 / GAMMA * (e / w**2 - d / w), 1e-300)
    rho, v = d / w, sx / psi4 / (tau + d + p)
    low = (d <= 100 * ATM) | (tau <= 0)
    return np.where(low, ATM, rho), np.where(low, 0, v), np.where(low, thin, p)


def cons(rho, v, p, g):
    v2 = g * (v**2).sum(0)
    w = 1 / np.sqrt(1 - v2)
    e = (rho + GAMMA / G1 * p) * w**2
    return np.stack([rho * w, *(e * g * v), e - p - rho * w]) * g**1.5


def rhs(u, chi, al, face, thin):
    rho, v, p = recover(u, 1 / chi, thin)
    rho, p, v = pad(rho), pad(p), np.stack([pad(v[i], VEC[i]) for i in range(3)])
    u = np.stack([pad(u[0]), *(pad(u[1 + i], VEC[i]) for i in range(3)), pad(u[4])])
    chi, al = pad(chi), pad(al)
    g0 = 1 / chi
    out = np.zeros_like(u)
    for a in range(3):
        at = lambda f, k: np.roll(f, -k, f.ndim - 3 + a)
        mean = (lambda f: (f + at(f, 1)) / 2) if face[0] == "2" else (lambda f: (9 * (f + at(f, 1)) - at(f, -1) - at(f, 2)) / 16)
        alf, g = mean(al), (mean(g0) if face[1] == "g" else 1 / mean(chi))

        def sides(f):
            l, r = f - at(f, -1), at(f, 1) - f
            m = np.where(l * r > 0, np.sign(l) * np.minimum(np.minimum(2 * abs(l), 2 * abs(r)), abs(l + r) / 2), 0)
            return f + m / 2, at(f - m / 2, 1)

        prim = list(zip(sides(rho), sides(v), sides(p)))
        parts = []
        for r, w, q in prim:
            c = cons(r, w, q, g)
            f = c * alf * w[a]
            f[1 + a] += alf * g**1.5 * q
            f[4] += alf * g**1.5 * q * w[a]
            v2 = g * (w**2).sum(0)
            c2 = GAMMA * q / (r + GAMMA / G1 * q)
            root = np.sqrt(np.maximum(c2 * (1 - v2) * ((1 - v2 * c2) / g - w[a] ** 2 * (1 - c2)), 0))
            parts.append((c, f, alf * (w[a] * (1 - c2) - root) / (1 - v2 * c2), alf * (w[a] * (1 - c2) + root) / (1 - v2 * c2)))
        (ul, fl, ml, pl), (ur, fr, mr, pr) = parts
        lo, hi = np.minimum(np.minimum(ml, mr), 0), np.maximum(np.maximum(pl, pr), 0)
        f = (hi * fl - lo * fr + lo * hi * (ur - ul)) / (hi - lo)
        out -= (f - at(f, -1)) / s.H
        d = lambda f: (8 * (at(f, 1) - at(f, -1)) - at(f, 2) + at(f, -2)) / (12 * s.H)
        v2 = g0 * (v**2).sum(0)
        trace = (rho + GAMMA / G1 * p) / (1 - v2) * v2 + 3 * p
        out[1 + a] += -(u[4] + u[0]) * d(al) + g0**1.5 * al / 2 * trace * (-d(chi) / chi)
        out[4] -= chi * u[1 + a] * d(al)
    return out[:, NG:-NG, NG:-NG, NG:-NG]


def step(b, face, thin):
    """one step; the change of D, S_i, tau"""
    chi, al = b[0], b[18]
    u0 = u = b[22:27]
    for x, y, z in ((1, 0, 1), (3 / 4, 1 / 4, 1 / 4), (1 / 3, 2 / 3, 2 / 3)):
        u = x * u0 + y * u + z * s.DT * rhs(u, chi, al, face, thin)
    return u - u0


_, b = s.states(THEIRS)
ours = s.step(PROGRAM, WORK, b[0], "gamma=2.00001")
E, OWN = (b[1] - ours)[22:27], (ours - b[0])[22:27]
# points that are reset at the end of the step are left out: there both write their own thin gas
gas = b[1][27] > 1.5e-10
zones = {"inside": s.INBOX & s.ZONES["inside"], "surface": s.INBOX & s.ZONES["surface"] & gas & (ours[27] > 1.5e-10)}
FIELDS = {"D": [0], "S": range(1, 4), "tau": [4]}
base = step(b[0], "2g", 1e-16)
row = lambda e, r: "   ".join(z + " " + " ".join(f"{f} {s.rms(e, i, w) / s.rms(r, i, w):7.1%}" for f, i in FIELDS.items()) for z, w in zones.items())
print("the copy against Roemer's own step, off by:            ", row(base - OWN, OWN))
print("left of the difference of the two codes, nothing fitted:")
for face, name in (("2g", "ours at the face"), ("4g", "4 points of alpha, gamma_ij"), ("4c", "4 points of alpha, chi, gt")):
    for thin in (1e-16, 1e-18):
        print(f"  {name:28} thin gas's pressure {thin:.0e}:   ", row(E - (step(b[0], face, thin) - base), E))
print("points:", {z: int(w.sum()) for z, w in zones.items()})
