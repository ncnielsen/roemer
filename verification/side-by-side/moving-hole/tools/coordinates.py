"""Where the horizon lies in harmonic coordinates that start as Kerr-Schild ones, for a hole at rest: coordinates.py [SPACING=0.05]    (numpy, scipy; half a minute)

No simulation and neither code: both harmonic coordinates, X^i = f(t, r) n^i and T = t + tau(t, r), solve the wave equation on the exact hole (M = 1),
from X = x, T = t with the time derivatives that belong to unchanged lapse and shift. Fourth-order differences, RK4. The printed table is quoted in ../PLAN.md, section 5."""
import sys

import numpy as np
from scipy.interpolate import CubicSpline

h = float(sys.argv[1]) if len(sys.argv) > 1 else 0.05
r = np.arange(1.0, 125, h)                                     # the end cannot reach the hole before t = 60; the beginning lies inside the horizon, nothing comes from it
dt, at_horizon = 0.4 * h, int(round(1 / h))


def d(u):
    o = np.zeros_like(u)
    o[2:-2] = (8 * (u[3:-1] - u[1:-3]) - (u[4:] - u[:-4])) / 12 / h
    o[0] = (-25 * u[0] + 48 * u[1] - 36 * u[2] + 16 * u[3] - 3 * u[4]) / 12 / h
    o[1] = (-3 * u[0] - 10 * u[1] + 18 * u[2] - 6 * u[3] + u[4]) / 12 / h
    return o


def smooth(u):
    o = np.zeros_like(u)
    o[3:-3] = (u[6:] - 6 * u[5:-1] + 15 * u[4:-2] - 20 * u[3:-3] + 15 * u[2:-4] - 6 * u[1:-5] + u[:-6]) / 64 / h
    return o


def rates(y, l, source):
    """y = (u, du/dr, du/dt) with u = f - r (l = 1) or tau (l = 0); g^tt = -(1 + 2/r), g^tr = 2/r, g^rr = 1 - 2/r"""
    u, p, q = y
    dq = (4 / r * d(q) + 2 / r**2 * q + (1 - 2 / r) * d(p) + (2 / r - 2 / r**2) * p - l * (l + 1) * u / r**2 + source) / (1 + 2 / r)
    return np.array([q, d(q), dq]) + 0.3 * np.array([smooth(v) for v in y])


state = {1: np.zeros((3, len(r))), 0: np.zeros((3, len(r)))}
source = {1: -2 / r**2, 0: 2 / r**2}                           # the wave operator on r n^i and on t
times, X, T = [], [], []
for k in range(int(round(60 / dt)) + 1):
    if k % round(0.5 / dt) == 0:
        times.append(k * dt)
        X.append(r + state[1][0])
        T.append(k * dt + state[0][0])
    for l, y in state.items():
        a = rates(y, l, source[l])
        b = rates(y + dt / 2 * a, l, source[l])
        c = rates(y + dt / 2 * b, l, source[l])
        e = rates(y + dt * c, l, source[l])
        state[l] = y + dt / 6 * (a + 2 * b + 2 * c + e)
radius = CubicSpline(np.array(T)[:, at_horizon], np.array(X)[:, at_horizon])
fine = np.arange(0, 50, 0.1)
print(f"spacing {h}: least radius of the horizon {radius(fine).min():.4f} at T = {fine[radius(fine).argmin()]:.1f}; fastest fall {-radius(fine, 1).min():.3f} a unit of time")
print("T, radius:", ", ".join(f"{t} {radius(t):.3f}" for t in (0, 2, 4, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50)))
