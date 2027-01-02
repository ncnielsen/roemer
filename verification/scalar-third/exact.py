"""Settled scalar field on Kerr, averaged over the horizon; no grid, numpy only.

Stationary and axisymmetric, in Kerr's r and c = cos(theta), M = 1:
    d/dr(D dphi/dr) + d/dc((1 - c^2) dphi/dc) = -lambda S G,
    D = r^2 - 2 r + a^2,  S = r^2 + a^2 c^2.
S G = 48 S Re[(r - i a c)^-6].  The area of the horizon is uniform in c, so only
the mode l = 0 enters the average.  Two calculations:
  quadrature(a): first integral in closed form in r, then Gauss quadrature;
  modes(a):      Chebyshev collocation in x = 1/r for l = 0, 2, ..., then the
                 average over the horizon taken from the summed modes.
"""
import sys
import numpy as np


def horizon(a):
    return 1.0 + np.sqrt(1.0 - a * a)


def quadrature(a, n=80, nc=60):
    rp = horizon(a)
    c, wc = np.polynomial.legendre.leggauss(nc)
    x, wx = np.polynomial.legendre.leggauss(n)
    x = 0.5 * (x + 1) / rp
    wx = 0.5 * wx / rp

    def q(r):
        v = r - 1j * a * c
        return (-1 / (3 * v**3) - 1j * a * c / (2 * v**4)).real

    total = 0.0
    for xi, wi in zip(x, wx):
        r = 1 / xi
        flux = 24 * np.sum(wc * (q(r) - q(rp)))      # integral of S_0 from r+ to r
        total += wi * flux / (1 - 2 * xi + a * a * xi * xi)
    return total


def cheb(n):
    k = np.arange(n + 1)
    x = np.cos(np.pi * k / n)
    w = np.ones(n + 1)
    w[0] = w[-1] = 2.0
    w *= (-1.0) ** k
    dx = x[:, None] - x[None, :] + np.eye(n + 1)
    d = np.outer(w, 1 / w) / dx
    return x, d - np.diag(d.sum(axis=1))


def modes(a, n=48, lmax=16, nc=60):
    rp = horizon(a)
    y, d = cheb(n)
    x = 0.5 * (y + 1) / rp           # x[0] = horizon, x[-1] = infinity
    d = d * 2 * rp
    c, wc = np.polynomial.legendre.leggauss(nc)
    big = np.diag(1 - 2 * x + a * a * x * x)
    op = d @ big @ d
    hor = np.zeros(nc)
    for l in range(0, lmax + 1, 2):
        pl = np.polynomial.legendre.Legendre.basis(l)(c)
        # S G = x^4 * 48 Re[(1 + i a c x)/(1 - i a c x)^5]
        t = 1j * a * np.outer(x, c)
        s = (2 * l + 1) / 2 * ((48 * ((1 + t) / (1 - t) ** 5).real) @ (wc * pl))
        if l == 0:
            m = op.copy()
            b = -s * x**2
            m[-1] = 0
            m[-1, -1] = 1
            b[-1] = 0
        else:
            m = np.diag(x**2) @ op - l * (l + 1) * np.eye(n + 1)
            b = -s * x**4
        hor += np.linalg.solve(m, b)[0] * pl
    return 0.5 * np.sum(wc * hor), hor[np.argmin(abs(c))], hor[-1]


class Settled:
    """The settled field phi/lambda at any r >= 0.7, also inside the horizon, for W = 1.

    The same modes on 0 <= 1/r <= 1/0.7.  Only the solution that is smooth at the
    horizon is a polynomial there, so the horizon needs no condition.
    """

    def __init__(self, a, inner=0.7, n=70, lmax=28, nc=80):
        if not 1 - np.sqrt(1 - a * a) < inner:
            raise SystemExit("the settled field is singular at the inner horizon")
        self.a, self.inner = a, inner
        y, d = cheb(n)
        x = 0.5 * (y + 1) / inner
        d = d * 2 * inner
        c, wc = np.polynomial.legendre.leggauss(nc)
        op = d @ np.diag(1 - 2 * x + a * a * x * x) @ d
        t = 1j * a * np.outer(x, c)
        sg = 48 * ((1 + t) / (1 - t) ** 5).real          # S G = x^4 sg
        self.coef = np.zeros((lmax + 1, n + 1))
        v = np.polynomial.chebyshev.chebvander(y, n)
        for l in range(0, lmax + 1, 2):
            pl = np.polynomial.legendre.Legendre.basis(l)(c)
            s = (2 * l + 1) / 2 * (sg @ (wc * pl))
            if l == 0:
                m, b = op.copy(), -s * x**2
                m[-1], b[-1] = 0, 0
                m[-1, -1] = 1
            else:
                m, b = np.diag(x**2) @ op - l * (l + 1) * np.eye(n + 1), -s * x**4
            self.coef[l] = np.linalg.solve(v, np.linalg.solve(m, b))

    def __call__(self, r, c):
        """phi/lambda and its slope along r, at fixed c."""
        y = 2 * self.inner / r - 1
        f, g = np.zeros_like(r), np.zeros_like(r)
        cheby, legen = np.polynomial.chebyshev, np.polynomial.legendre
        for l in range(0, len(self.coef), 2):
            pl = legen.Legendre.basis(l)(c)
            f += pl * cheby.chebval(y, self.coef[l])
            g += pl * cheby.chebval(y, cheby.chebder(self.coef[l]))
        return f, g * (-2 * self.inner / r**2)


if __name__ == "__main__":
    for a in [float(v) for v in sys.argv[1:]] or [0.0, 0.5, 0.6]:
        m = modes(a)
        print(f"a={a:g}  average/lambda: quadrature {quadrature(a):.14f}  modes {m[0]:.14f}"
              f"  (near equator {m[1]:.6f}, near pole {m[2]:.6f})")
