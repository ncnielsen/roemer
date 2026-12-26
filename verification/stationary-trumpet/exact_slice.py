"""The slice of PLAN.md, solved a second time for judge.py and for the program's `accept`; numpy only. Mass 1, eta = 1.
    python3 -I exact_slice.py R...      prints r, R, q, lapse and K for radii r from 1e-4 to 2e4, one line each
    python3 -I exact_slice.py           the numbers of the solution: horizon, throat, the smallest distance of the shift from the driver's speed

The slice (Hannam et al. 2008, Eqs. 34, 39 and 43 with n = 2): a^2 = 1 - 2/R + b^2, b = C e^(a/2)/R^2.
The coordinates: r(R) such that the shift is at rest for d_t beta^i = 3/4 Gamma~^i - eta beta^i + beta^j d_j beta^i. With q = r R'/(R a) the conformal
metric is q^(4/3) along the radius and q^(-2/3) across it, Gamma~^r = -[(q^(-4/3))' + (2/r)(q^(-4/3) - q^(2/3))], and beta^r = a b/R' = r b/(R q).

Method: x = ln r, unknowns S = ln R and q, on 24 joined intervals with 21 Chebyshev points each, all solved at once by Newton's method:
    S_x = q a,     -3/4 [(q^(-4/3))_x + 2 (q^(-4/3) - q^(2/3))] - eta r beta + beta beta_x = 0,
where the derivatives of the products are taken as they stand. (The program in Rust eliminates them by hand, steps outwards with a Runge-Kutta
method and shoots.) At the throat the solution that grows as r^-3 is excluded: q = 1 + u0 (eta - u0) r^2/5. Far away q and ln(R/r) follow
their expansions in 1/r to second order."""
import math
import sys

import numpy as np

ETA = 1.0
S10 = math.sqrt(10)
C2 = (3 + S10) ** 3 * math.exp(3 - S10) / 128
RC = 0.25 / (S10 - 3)                                    # the areal radius where the two solutions of the equation for the lapse cross
SMALLEST, LARGEST = 1e-4, 2e4
WINDOW = 0.2


def _root(R):
    """The lapse away from the crossing: the larger root outside it, the smaller one inside, by Newton from outside the convex function's roots."""
    a = np.where(R > RC, 1.0, -0.5)
    for _ in range(100):
        e = C2 * np.exp(a) / R**4
        step = (a * a - 1 + 2 / R - e) / (2 * a - e)
        a = a - step
        if np.abs(step).max() < 1e-16:
            break
    return a


# around the crossing the lapse is a polynomial through values further away (an even number of points, so none lies on the crossing)
_t = np.cos(np.pi * (np.arange(36) + 0.5) / 36)
_fit = np.polynomial.chebyshev.Chebyshev.fit(RC + WINDOW * _t, _root(RC + WINDOW * _t), 35, domain=[RC - WINDOW, RC + WINDOW])
_slope = _fit.deriv()


def lapse(R):
    """(a, da/dR)."""
    R = np.atleast_1d(np.asarray(R, float))
    near = np.abs(R - RC) < 0.6 * WINDOW
    a = np.where(near, _fit(R), _root(np.where(near, 3.0, R)))
    b2 = C2 * np.exp(a) / R**4
    with np.errstate(all="ignore"):
        slope = np.where(near, _slope(R), 2 * (1 / R - 2 * b2) / (R * (2 * a - b2)))
    return a, slope


def normal_shift(a, R):
    return math.sqrt(C2) * np.exp(a / 2) / R**2


def _throat():
    lo, hi = 1.2, 1.4
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if _root(np.array([mid]))[0] < 0 else (lo, mid)
    return lo


THROAT = _throat()


class Solution:
    def __init__(self, eta=ETA, parts=24, n=20):
        self.edges = np.linspace(math.log(SMALLEST), math.log(LARGEST), parts + 1)
        half = 0.5 * (self.edges[1] - self.edges[0])
        k = np.arange(n + 1)
        self.t = -np.cos(np.pi * k / n)
        self.w = (-1.0) ** k
        self.w[[0, -1]] *= 0.5
        d = self.t[:, None] - self.t + np.eye(n + 1)
        D = self.w[None, :] / self.w[:, None] / d
        D -= np.diag(D.sum(1))
        m = n + 1
        x = np.concatenate([0.5 * (p + q) + half * self.t for p, q in zip(self.edges, self.edges[1:])])
        big = np.kron(np.eye(parts), D / half)
        r = np.exp(x)
        # at the throat
        u0 = normal_shift(0.0, THROAT) / THROAT
        inner = 1 + u0 * (eta - u0) * r[0] ** 2 / 5
        # far away: q = 1 + q1/r + q2/r^2, ln(R/r) = l1/r + l2/r^2
        k1 = eta * math.sqrt(C2 * math.e)
        q1 = k1 / 2
        q2 = q1**2 / 6 - k1 * (3.5 - 2 * q1)
        l1 = 1 - q1
        l2 = -0.5 * (q2 - q1 + l1 - 0.5)
        self.far = (q1, q2, l1, l2)

        def parts_of(S, q):
            R = np.exp(S)
            a = lapse(R)[0]
            return q * a, q ** (-4 / 3), r * normal_shift(a, R) / (R * q)                 # S_x, the metric's part, the shift

        def with_slopes(S, q):
            # derivatives of the three by S and q, by hand
            R = np.exp(S)
            a, da = lapse(R)
            f, g, v = parts_of(S, q)
            return (f, g, v), (q * da * R, 0 * q, v * (0.5 * da * R - 3)), (a, -4 / 3 * q ** (-7 / 3), -v / q)

        S, q = np.where(r > 1, np.log(r + 1 + 0.25 / r), np.log(THROAT + (2.25 - THROAT) * r ** 1.09)), np.ones_like(r)
        first = np.arange(parts) * m
        for self.steps in range(60):
            (f, g, v), (fS, gS, vS), (fq, gq, vq) = with_slopes(S, q)
            e1 = big @ S - f
            e2 = -0.75 * (big @ g + 2 * (g - q ** (2 / 3))) - eta * r * v + v * (big @ v)
            J = np.zeros((2 * len(x), 2 * len(x)))
            N = len(x)
            J[:N, :N] = big - np.diag(fS)
            J[:N, N:] = -np.diag(fq)
            J[N:, :N] = -0.75 * big * gS + np.diag(-1.5 * gS - eta * r * vS + (big @ v) * vS) + v[:, None] * big * vS
            J[N:, N:] = -0.75 * big * gq + np.diag(-1.5 * (gq - 2 / 3 * q ** (-1 / 3)) - eta * r * vq + (big @ v) * vq) + v[:, None] * big * vq
            # the first point of each interval joins it to the one before; the two free ones take the conditions at the ends
            for i in first:
                J[i], J[N + i] = 0, 0
                if i:
                    J[i, i], J[i, i - 1], e1[i] = 1, -1, S[i] - S[i - 1]
                    J[N + i, N + i], J[N + i, N + i - 1], e2[i] = 1, -1, q[i] - q[i - 1]
            J[0, N - 1], e1[0] = 1, S[-1] - x[-1] - l1 / r[-1] - l2 / r[-1] ** 2
            J[N, N], e2[0] = 1, q[0] - inner
            step = np.linalg.solve(J, np.concatenate([e1, e2]))
            size = np.abs(step).max()
            step *= min(1.0, 0.2 / size)
            S, q = S - step[:N], q - step[N:]
            if size < 1e-11:
                break
        else:
            raise RuntimeError(f"no solution: the last step was {size}")
        self.x, self.S, self.q, self.r = x, S.reshape(parts, m), q.reshape(parts, m), r
        shift = parts_of(S, q)[2]
        self.closest = float((q ** (-4 / 3) - shift**2).min())             # 0 where the shift reaches the driver's speed

    def at(self, r):
        """(R, q) at radii r."""
        r = np.atleast_1d(np.asarray(r, float))
        x = np.log(r)
        if x.min() < self.edges[0] - 1e-12 or x.max() > self.edges[-1] + 1e-12:
            raise ValueError("a radius outside the solution")
        i = np.clip(np.searchsorted(self.edges, x, side="right") - 1, 0, len(self.edges) - 2)
        t = 2 * (x - self.edges[i]) / (self.edges[1] - self.edges[0]) - 1
        d = t[:, None] - self.t
        hit = np.abs(d) < 1e-15
        w = np.where(hit.any(1)[:, None], hit, self.w / np.where(hit, 1, d))
        w = w / w.sum(1)[:, None]
        return np.exp((w * self.S[i]).sum(1)), (w * self.q[i]).sum(1)


_solution = None


def exact(r):
    """What the slice has at the radii r: lapse, areal radius, K, q and chi."""
    global _solution
    _solution = _solution or Solution()
    r = np.atleast_1d(np.asarray(r, float))
    R, q = _solution.at(r)
    a, slope = lapse(R)
    return {"alpha": a, "areal": R, "K": 0.5 * normal_shift(a, R) * slope, "q": q, "chi": (r / R) ** 2 * q ** (-2 / 3)}


def horizon():
    """The radius r where R = 2."""
    lo, hi = 0.5, 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if exact(mid)["areal"][0] < 2 else (lo, mid)
    return lo


if __name__ == "__main__":
    if len(sys.argv) > 1:
        radii = np.array([float(v) for v in sys.argv[1:]])
        e = exact(radii)
        for row in zip(radii, e["areal"], e["q"], e["alpha"], e["K"]):
            print(*(repr(float(v)) for v in row))
    else:
        h = horizon()
        e = exact(h)
        r = np.geomspace(1e-3, 200, 4000)
        q = exact(r)["q"]
        print(f"Newton steps {_solution.steps + 1}; throat R = {THROAT:.10f}; horizon r = {h:.10f}, there q = {e['q'][0]:.8f}, lapse {e['alpha'][0]:.8f}, K {e['K'][0]:.8f}")
        print(f"q from {q.min():.6f} at r = {r[q.argmin()]:.3f} to {q.max():.6f} at r = {r[q.argmax()]:.3f}; smallest q^(-4/3) - beta^2: {_solution.closest:.4f}")
