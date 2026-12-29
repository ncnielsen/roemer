#!/usr/bin/env python3
"""transport.py: stationary transport in a static sphere, and its checks 1 to 3 (run alone: NR_EOS_TABLE needed for the metric of check 3).

The metric enters through the proper length lam along the radius and x = (areal radius)/(lapse): with I' = lapse^p I (p = 4 energy,
3 number, 0 occupation) the equation along a ray with impact parameter b is dI'/dl = j' - k I' + ks J', and cos(theta)^2 = 1 - b^2/x^2.
The flux through a sphere, seen at infinity, is 16 pi^2 x^2 H' per unit of j."""
import numpy as np
from scipy.linalg import solve_banded


class Sphere:
    """Nodes from the centre outwards; one ray tangent to every node, the first through the centre."""

    def __init__(self, lam, x):
        self.lam, self.x, self.n = lam, x, len(x)
        self.dlam = np.diff(lam)
        mu = np.sqrt(np.maximum(1 - (x[None, :] / np.maximum(x, 1e-30)[:, None]) ** 2, 0))  # mu[node, ray]
        self.mu = [mu[i, :i + 1] for i in range(self.n)]
        g = self.dlam / np.diff(x)
        s = np.sqrt(np.maximum(x[:, None] ** 2 - x[None, :] ** 2, 0))
        self.dl = [g[i] * (s[i + 1, :i + 1] - s[i, :i + 1]) for i in range(self.n - 1)]
        self.w = [self.weights(m) for m in self.mu]
        self.vol = x**2 * 0.5 * (np.concatenate(([0], self.dlam)) + np.concatenate((self.dlam, [0])))
        self.xf2 = (0.5 * (x[1:] + x[:-1])) ** 2

    @staticmethod
    def weights(m):
        """Weights of int I mu^p dmu over 0..1, p = 0, 1, 2, for I linear in mu between the rays (m falls from 1 to 0)."""
        w = np.zeros((3, len(m)))
        if len(m) == 1:
            w[:, 0] = 1, 0.5, 1 / 3
            return w
        b, a = m[:-1], m[1:]
        d = b - a
        w[0, 1:] += d / 2
        w[0, :-1] += d / 2
        w[1, 1:] += d * (2 * a + b) / 6
        w[1, :-1] += d * (a + 2 * b) / 6
        w[2, 1:] += d * (3 * a * a + 2 * a * b + b * b) / 12
        w[2, :-1] += d * (a * a + 2 * a * b + 3 * b * b) / 12
        return w

    def rays(self, k, S):
        """J, H, K at every node from the source function S, linear in the depth between nodes."""
        n = self.n
        out = np.zeros((3, n))
        coef = []
        for i in range(n - 1):
            t = 0.5 * (k[i] + k[i + 1]) * self.dl[i]
            e = np.exp(-t)
            small = t < 1e-3
            m = np.where(small, 1 - t / 2 + t * t / 6 - t**3 / 24, -np.expm1(-t) / np.where(small, 1, t))
            near = np.where(small, t / 2 - t * t / 6 + t**3 / 24, 1 - m)  # weight of the end the ray arrives at
            coef.append((e, near, m - e))
        I = np.zeros(n)
        inward = [None] * n
        inward[-1] = I
        for i in range(n - 2, -1, -1):
            e, near, far = coef[i]
            I = I[:i + 1] * e + near * S[i] + far * S[i + 1]
            inward[i] = I
        sign = np.array([1, -1, 1])
        for i in range(n):
            if i == 0:
                I = inward[0]
            else:
                e, near, far = coef[i - 1]
                I = np.append(I * e + near * S[i] + far * S[i - 1], inward[i][-1])
            out[:, i] = 0.5 * (self.w[i] @ I + sign * (self.w[i] @ inward[i]))
        return out

    def solve(self, j, ka, ks, tol=1e-9, most=200):
        """x^2 H' at the surface from the moments and from the rays, J', and the number of iterations. j per solid angle."""
        n, k = self.n, ka + ks
        f, h = np.full(n, 1 / 3), 0.5
        dt = 0.5 * (k[1:] + k[:-1]) * self.dlam
        dlx = np.diff(np.log(np.maximum(self.x, 1e-300)))
        last, was = 0.0, np.zeros(n)
        for it in range(1, most + 1):
            g = (3 * f - 1) / f
            s = 0.5 * (g[1:] + g[:-1]) * dlx
            s[0] = 0.0
            lq = np.concatenate(([0], np.cumsum(s)))
            q = np.exp(lq)
            a = self.xf2 / (np.exp(0.5 * (lq[1:] + lq[:-1])) * dt)
            fq = f * q
            m = np.zeros((3, n))
            m[1] = self.vol * ka
            m[1, :-1] += a * fq[:-1]
            m[1, 1:] += a * fq[1:]
            m[1, -1] += self.x[-1] ** 2 * h
            m[0, 1:] = -a * fq[1:]
            m[2, :-1] = -a * fq[:-1]
            J = solve_banded((1, 1), m, self.vol * j)
            flux = self.x[-1] ** 2 * h * J[-1]
            r = self.rays(k, (j + ks * J) / k)
            f, h = r[2] / r[0], r[1, -1] / r[0, -1]
            if abs(flux - last) <= tol * abs(flux) and np.max(abs(J - was) / J) <= 100 * tol:
                break
            last, was = flux, J
        return flux, self.x[-1] ** 2 * r[1, -1], J, it


def check1():
    ok = True
    for t in (0.1, 1.0, 10.0):
        e = []
        for n in (200, 400):
            u = np.linspace(0, 1, n + 1)
            x = 1 - (1 - u) ** 2 * (1 - 0) if t > 5 else u
            got = Sphere(x, x).solve(np.full(n + 1, t), np.full(n + 1, t), np.zeros(n + 1))[0]
            exact = 0.25 - (1 - np.exp(-2 * t) * (1 + 2 * t)) / (8 * t * t)  # H = 1/2 int mu (1 - exp(-2 t mu)) dmu
            e.append(got / exact - 1)
        ok &= abs(e[-1]) < 5e-3
        print(f"check 1, absorbing sphere, depth {t}: L over the closed formula - 1 = {e[0]:+.2e}, {e[1]:+.2e} (half the steps)")
    return ok


def check2():
    k = 2000.0
    depth = np.concatenate(([0], np.geomspace(1e-3, k / 2, 500), np.linspace(k / 2, k, 60)[1:]))
    x = np.sort(1 - depth / k)
    x[0] = 0
    n = len(x)
    s = Sphere(x, x)
    j = np.where(x < 0.3, 1.0, 0.0)
    flux, _, J, it = s.solve(j, np.zeros(n), np.full(n, k))
    H = flux / np.maximum(x, 1e-30) ** 2
    edge = J[-1] / H[-1]
    # 3 H (tau + q) = J in a plane layer; the sphere's curvature is taken out with J - 3 F k (1/x - 1)
    i = np.argmin(abs(depth[::-1] - 8.0))
    q = (J[i] - 3 * flux * k * (1 / x[i] - 1)) / (3 * flux)
    print(f"check 2, scattering sphere, depth {k:.0f}: J/H at the surface over sqrt 3 - 1 = {edge / 3**0.5 - 1:+.2e}; Hopf's constant at depth 8: {q:.4f} ({q / 0.710446 - 1:+.2e}); {it} iterations")
    return abs(edge / 3**0.5 - 1) < 5e-3 and abs(q / 0.710446 - 1) < 5e-3


def check3(packets=1000000, seed=1, step=0.01):
    """Monte Carlo in star 1's metric: packets go straight in steps of the ray's own geometry, no moments, no mean intensity."""
    from stars import STARS, structure
    s = structure(next(iter(STARS)))
    r = np.linspace(0, s.r[-1], 1201)
    x = np.interp(r, s.r, s.areal / np.exp(s.nu)) * (r > 0)
    lam = np.concatenate(([0], np.cumsum(0.5 * np.diff(r) * (lambda v: v[1:] + v[:-1])(np.interp(r, s.r, s.areal / s.r)))))
    al = np.exp(np.interp(r, s.r, s.nu))
    u = lam / lam[-1]
    ks, ka, j = 8 / lam[-1] * (1 - 0.75 * u**2), 0.8 / lam[-1] * (1 - 0.75 * u**2), al**4 * (0.1 + u**2)
    sp = Sphere(lam, x)
    F = sp.solve(j, ka, ks)[0]
    half = Sphere(lam[::2], x[::2]).solve(j[::2], ka[::2], ks[::2])[0]
    made = np.concatenate(([0], np.cumsum(0.5 * sp.dlam * ((x**2 * j)[1:] + (x**2 * j)[:-1]))))
    share = F / made[-1]
    rng = np.random.default_rng(seed)
    out, total = 0, 0
    for _ in range(packets // 200000):
        m = 200000
        L = np.interp(rng.random(m) * made[-1], made, lam)
        mu = 2 * rng.random(m) - 1
        while len(L):
            X = np.interp(L, lam, x)
            b2 = X * X * (1 - mu * mu)
            # one step d of proper length: in the locally flat picture x changes as along a straight line scaled by g = dx/dlam
            d = np.minimum(step * lam[-1], np.maximum(10 * step * L, 0.2 * step * lam[-1]))
            k = np.interp(L + 0.5 * mu * d, lam, ks + ka)  # at the middle of the step
            free = rng.exponential(size=len(L)) / k
            hit = free < d
            d = np.where(hit, free, d)
            g = np.interp(L + 0.5 * mu * d, 0.5 * (lam[1:] + lam[:-1]), np.diff(x) / sp.dlam)
            t = X * mu + g * d
            Xn = np.sqrt(b2 + t * t)
            Ln = np.interp(Xn, x, lam, right=lam[-1] * 2)
            gone = Xn >= x[-1]
            out += int(gone.sum())
            mun = t / Xn
            hit &= ~gone
            p = np.interp(np.minimum(Ln, lam[-1]), lam, ka / (ks + ka))
            dead = hit & (rng.random(len(L)) < p)
            mun = np.where(hit, 2 * rng.random(len(L)) - 1, mun)
            keep = ~gone & ~dead
            L, mu = Ln[keep], mun[keep]
        total += m
    got = out / total
    sigma = np.sqrt(got * (1 - got) / total)
    depth = np.trapezoid(ks, lam), np.trapezoid(ka, lam)
    print(f"check 3, star 1's metric, step {step}, depths {depth[0]:.2f} (scattering) and {depth[1]:.2f} (absorption): share that escapes {share:.5f} (twice the steps {half / made[-1]:.5f}); Monte Carlo {got:.5f} +- {sigma:.5f}: {(got - share) / sigma:+.2f} standard deviations, one is {sigma / got:.2%}")
    return abs(got - share) < 3 * sigma and sigma / got <= 3e-3


if __name__ == "__main__":
    print("met" if check1() else "MISSED")
    print("met" if check2() else "MISSED")
    check3(seed=2, step=0.02)
    print("met" if check3() else "MISSED")
