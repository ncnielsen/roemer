"""Shared by the tools of ../PLAN.md: modes, radii, and energy and angular momentum of a strain."""
import numpy as np
from scipy.interpolate import CubicSpline

MASS, RADII = 1.01, (30.0, 40.0, 50.0)                      # of the run R1, as in check 8 of the soft checks
MODES = [(l, m) for l in (2, 3, 4) for m in range(-l, l + 1)]


def areal(r):
    return r * (1 + MASS / 2 / r) ** 2


def tortoise(R):
    return R + 2 * MASS * np.log(R / 2 / MASS - 1)


def save(path, u, h):
    """h[l, m] = R times the strain at infinity, on the retarded times u."""
    names = [f"rh_l{l}m{m}_{q}" for l, m in MODES for q in ("re", "im")]
    np.savetxt(path, np.c_[u, np.stack([f(h[k]) for k in MODES for f in (np.real, np.imag)], 1)], delimiter=",", header="u," + ",".join(names), comments="")


def read(path):
    """The strain in a table of ours (`roemer waves --out`) or of save()."""
    with open(path) as f:
        names = f.readline().strip().split(",")
    d = np.loadtxt(path, delimiter=",", skiprows=1)
    c = {n: d[:, i] for i, n in enumerate(names)}
    return c["u"], {(l, m): c[f"rh_l{l}m{m}_re"] + 1j * c[f"rh_l{l}m{m}_im"] for l, m in MODES}


def energy_and_momentum(u, h):
    """E = 1/16pi sum int |dh/du|^2, J = 1/16pi sum m int Im(h* dh/du), signed so that a wave exp(-i m W u) with W > 0 carries J > 0"""
    E = J = 0.0
    for (l, m), y in h.items():
        d = CubicSpline(u, y).derivative()(u)
        E += np.trapezoid(abs(d) ** 2, u)
        J -= m * np.trapezoid((np.conj(y) * d).imag, u)
    return E / 16 / np.pi, J / 16 / np.pi
