"""Exact average of the scalar over the horizon of a Kerr hole (mass 1) at weak coupling, in units of lambda/M^2.
Written from Box phi = -lambda G (East & Ripley 2021) and the Gauss-Bonnet scalar of Kerr, not from the solver.
The l = 0 part phi_0 of the static field obeys d/dr(Delta dphi_0/dr) = -S_0(r), S_0 = 1/2 int Sigma G dcos(theta); regular at the horizon, zero at infinity;
the horizon's area element is even in cos(theta), so the average over the horizon is phi_0(r_+)."""
import numpy as np


def horizon_average(a):
    c, wc = np.polynomial.legendre.leggauss(64)
    x, wx = np.polynomial.legendre.leggauss(400)
    x, wx = 0.5 * (x + 1), 0.5 * wx
    rp, rm = 1 + np.sqrt(1 - a * a), 1 - np.sqrt(1 - a * a)

    def source(r):
        r = np.atleast_1d(r)[:, None]
        z = a * c[None, :]
        s = r * r + z * z
        g = 48 * (r * r - z * z) * (s**2 - 16 * r * r * z * z) / s**6
        return 0.5 * (s * g * wc).sum(1)

    total = 0.0
    for u, w in zip(x, wx):                      # r = r_+/u
        r = rp / u
        q = rp / (1 - (1 - u) * x)               # from r_+ to r, even in 1/r
        inner = (source(q) * q**2 / rp * (1 - u) * wx).sum()
        total += w * rp / u**2 * inner / ((r - rp) * (r - rm))
    return total


if __name__ == "__main__":
    for a in (0.0, 0.3, 0.5, 0.7):
        print(a, f"{horizon_average(a):.8f}")
