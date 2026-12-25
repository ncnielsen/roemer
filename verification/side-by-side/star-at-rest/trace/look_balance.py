#!/usr/bin/env python3
"""The candidates for the balance at rest (PLAN.md, the second look): python3 look_balance.py PROGRAM THEIRS.all WORK"""
import sys

import numpy as np

import star_steps as s

PROGRAM, THEIRS, WORK = sys.argv[1:4]
G, GAMMA, NG = 1.00001, 2.00001, 4


def pad(f):
    """mirrored below, the last value repeated above (only the box is used)"""
    return np.pad(np.pad(f, ((NG, 0),) * 3, "symmetric"), ((0, NG),) * 3, "edge")


def rhs(b, face, order, thin=None):
    """D and S_i's rates for gas at rest in a conformally flat metric, from our own equations: MC, HLLE"""
    chi, al, rho, p = (pad(b[i]) for i in (0, 18, 27, 31))
    if thin is not None:
        p = np.where(rho < 1.5e-10, thin, p)
    psi4 = 1 / chi
    h = lambda r, q: 1 + GAMMA / G * q / r
    out = np.zeros((4, *chi.shape))
    for a in range(3):
        at = lambda f, k: np.roll(f, -k, a)
        mean = (lambda f: (f + at(f, 1)) / 2) if face[0] == "2" else (lambda f: (9 * (f + at(f, 1)) - at(f, -1) - at(f, 2)) / 16)
        alf, g = mean(al), (mean(psi4) if face[1] == "g" else 1 / mean(chi))

        def sides(f):
            l, r = f - at(f, -1), at(f, 1) - f
            m = np.where(l * r > 0, np.sign(l) * np.minimum(np.minimum(2 * abs(l), 2 * abs(r)), abs(l + r) / 2), 0)
            return f + m / 2, at(f - m / 2, 1)

        (rl, rr), (pl, pr) = sides(rho), sides(p)
        c = np.maximum(*(np.sqrt(GAMMA * q / (r * h(r, q))) for r, q in ((rl, pl), (rr, pr)))) * alf / np.sqrt(g)
        sg = g**1.5
        flux_d, flux_s = -c / 2 * sg * (rr - rl), alf * sg * (pl + pr) / 2
        out[0] -= (flux_d - at(flux_d, -1)) / s.H
        out[1 + a] -= (flux_s - at(flux_s, -1)) / s.H
        w = {2: (1 / 2,), 4: (2 / 3, -1 / 12), 6: (3 / 4, -3 / 20, 1 / 60)}[order]
        d = lambda f: sum(c * (at(f, k + 1) - at(f, -k - 1)) for k, c in enumerate(w)) / s.H
        # the derivative of gamma_ij = 1/chi from that of chi, as ours
        out[1 + a] += psi4**1.5 * (-(rho * h(rho, p) - p) * d(al) + 1.5 * al * p * chi * (-d(chi) / chi**2))
    return out[:, NG:-NG, NG:-NG, NG:-NG]


_, b = s.states(THEIRS)
ours = s.step(PROGRAM, WORK, b[0], "gamma=2.00001")
e, own = b[1] - ours, ours - b[0]
box, inside = s.INBOX & s.ZONES["inside"], s.INBOX & s.ZONES["surface"]
inside, surface = box, inside
base = rhs(b[0], "2g", 4)
left = lambda x, f, w: s.rms(x, f, w)
S = range(1, 4)
sel = lambda v: v[[22, 23, 24, 25]]
E, OWN = sel(e), sel(own)
print(f"the copy against Roemer's own step, inside: D {left(s.DT * base - OWN, [0], inside) / left(OWN, [0], inside):.1%}, S {left(s.DT * base - OWN, S, inside) / left(OWN, S, inside):.1%} off")
print("left of the difference (root mean square), no number fitted      inside D       S    surface D       S")
names = {"2g": "mean of alpha, gamma_ij (ours)", "2c": "mean of alpha, chi, gt", "4g": "4 points of alpha, gamma_ij", "4c": "4 points of alpha, chi, gt"}
for face, name in names.items():
    for order in (4, 2, 6):
        p = s.DT * (rhs(b[0], face, order) - base)
        r = [left(E - p, f, w) / left(E, f, w) for w in (inside, surface) for f in ([0], S)]
        print(f"  {name:32} derivatives of order {order}   " + "  ".join(f"{x:8.1%}" for x in r))
thin = s.DT * (rhs(b[0], "2g", 4, 1e-18) - rhs(b[0], "2g", 4, 1e-16))
print(f"the thin gas's pressure 1e-18 for 1e-16: D changes by at most {abs(thin[0][inside]).max():.1e} inside, {abs(thin[0][surface]).max():.1e} at the surface (the difference: {abs(E[0][surface]).max():.1e})")
