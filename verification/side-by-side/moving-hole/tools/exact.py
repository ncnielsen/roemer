"""The exact moving hole of ../PLAN.md, section 3, and an independent check of it: python3 -B exact.py [SPEED]     (some seconds; needs numpy only)

A Schwarzschild hole of mass 1 in harmonic coordinates (Cook & Scheel, Phys. Rev. D 56, 4775 (1997)), given a speed along x by a Lorentz transformation.
Written from the paper's formulas and the transformation alone. First derivatives are exact to rounding (a step in the imaginary direction),
second ones are differences of order 8 of the first."""
import sys

import numpy as np

ETA = np.diag([-1.0, 1.0, 1.0, 1.0])
D8 = {1: 4 / 5, 2: -1 / 5, 3: 4 / 105, 4: -1 / 280}


def at_rest(x):
    """g_ab of the hole at rest at the points x[3, n]; real or complex"""
    r = np.sqrt((x ** 2).sum(0))
    n = x / r
    a = 2 / (1 + r)
    rr, tangential = 1 + a + a ** 2 + a ** 3, (1 + 1 / r) ** 2
    g = np.zeros((4, 4, x.shape[1]), dtype=x.dtype)
    g[0, 0] = -(1 - a)                                                   # -(1 - 2M/R), R = r + M
    g[0, 1:] = g[1:, 0] = a ** 2 * n                                     # shift a^2 n / rr, lowered
    g[1:, 1:] = (rr - tangential) * n[:, None] * n[None] + tangential * np.eye(3)[:, :, None]
    return g


def metric(X, v):
    """g_ab at the events X[4, n] (time first) of the hole that passes the origin at time 0 with speed v along x"""
    w = 1 / np.sqrt(1 - v * v)
    L = np.eye(4)
    L[:2, :2] = [[w, -w * v], [-w * v, w]]                               # d(rest)/d(moving)
    rest = np.einsum("ab,bn->an", L, X)
    return np.einsum("ca,db,cdn->abn", L, L, at_rest(rest[1:]))


def derivative(X, v, e=1e-30):
    """d_c g_ab as [c, a, b, n]"""
    out = []
    for c in range(4):
        Y = X.astype(complex)
        Y[c] += 1j * e
        out.append(metric(Y, v).imag / e)
    return np.array(out)


def christoffel(X, v):
    """(inverse metric, Gamma^a_bc)"""
    up = np.moveaxis(np.linalg.inv(np.moveaxis(metric(X, v), 2, 0)), 0, 2)
    d = derivative(X, v)
    low = 0.5 * (np.einsum("bacn->abcn", d) + np.einsum("cabn->abcn", d) - d)       # Gamma_abc = (d_b g_ac + d_c g_ab - d_a g_bc)/2
    return up, np.einsum("adn,dbcn->abcn", up, low)


def change(f, X, h=0.01):
    """the four derivatives of f(X), first index"""
    out = []
    for c in range(4):
        s = 0
        for k, q in D8.items():
            Y, Z = X.copy(), X.copy()
            Y[c] += k * h
            Z[c] -= k * h
            s = s + q * (f(Y) - f(Z)) / h
        out.append(s)
    return np.array(out)


def ricci(X, v):
    G = christoffel(X, v)[1]
    d = change(lambda Y: christoffel(Y, v)[1], X)
    return np.einsum("aabcn->bcn", d) - np.einsum("caban->bcn", d) + np.einsum("aadn,dbcn->bcn", G, G) - np.einsum("acdn,dban->bcn", G, G)


def split(X, v):
    """lapse, shift, spatial metric, its inverse and determinant's root, and their derivatives [c, ...], c = 0 the time"""
    g, d = metric(X, v), derivative(X, v)
    up = np.moveaxis(np.linalg.inv(np.moveaxis(g[1:, 1:], 2, 0)), 0, 2)
    b = np.einsum("ijn,jn->in", up, g[0, 1:])
    lapse = np.sqrt((b * g[0, 1:]).sum(0) - g[0, 0])
    db = np.einsum("ijn,cjn->cin", up, d[:, 0, 1:] - np.einsum("cjkn,kn->cjn", d[:, 1:, 1:], b))
    da = (np.einsum("cin,in->cn", db, g[0, 1:]) + np.einsum("in,cin->cn", b, d[:, 0, 1:]) - d[:, 0, 0]) / (2 * lapse)
    root = np.sqrt(np.linalg.det(np.moveaxis(g[1:, 1:], 2, 0)))
    return {"lapse": lapse, "shift": b, "metric": g[1:, 1:], "inverse": up, "root": root, "d_lapse": da, "d_shift": db, "d_metric": d[:, 1:, 1:]}


def curvature(X, v):
    """K_ij = -(d_t gamma_ij - Lie_beta gamma_ij)/(2 lapse)"""
    q = split(X, v)
    s = np.einsum("kjn,ikn->ijn", q["metric"], q["d_shift"][1:])
    return -(q["d_metric"][0] - np.einsum("kn,kijn->ijn", q["shift"], q["d_metric"][1:]) - s - s.transpose(1, 0, 2)) / (2 * q["lapse"])


def horizon(v, t, n=48):
    """points on the moving horizon w^2 (x - v t)^2 + y^2 + z^2 = 1, their solid-angle weights, and d(point)/d(theta, phi)/sin(theta)"""
    w = 1 / np.sqrt(1 - v * v)
    mu, q = np.polynomial.legendre.leggauss(n)
    phi = 2 * np.pi * np.arange(2 * n) / (2 * n)
    mu, phi = (a.ravel() for a in np.meshgrid(mu, phi, indexing="ij"))
    s = np.sqrt(1 - mu ** 2)
    X = np.array([t + 0 * mu, v * t + mu / w, s * np.cos(phi), s * np.sin(phi)])
    a = np.array([-s / w, mu * np.cos(phi), mu * np.sin(phi)])
    b = np.array([0 * s, -np.sin(phi), np.cos(phi)])
    return X, np.repeat(q, 2 * n) * np.pi / n, a, b


def expansion(X, v):
    """of the outward light rays from the surface F = w^2 (x - v t)^2 + y^2 + z^2 = const: D_i s^i + K_ij s^i s^j - K"""
    w2 = 1 / (1 - v * v)

    def normal(Y):                                                       # sqrt(gamma) s^i, and s^i
        q = split(Y, v)
        dF = 2 * np.array([w2 * (Y[1] - v * Y[0]), Y[2], Y[3]])
        s = np.einsum("ijn,jn->in", q["inverse"], dF)
        s = s / np.sqrt((s * dF).sum(0))
        return q["root"] * s, s, q
    _, s, q = normal(X)
    K = curvature(X, v)
    d = change(lambda Y: normal(Y)[0], X)
    return sum(d[i + 1, i] for i in range(3)) / q["root"] + np.einsum("ijn,in,jn->n", K, s, s) - np.einsum("ijn,ijn->n", q["inverse"], K)


def main(v):
    rng = np.random.default_rng(1)
    n = 200
    r, u = np.exp(rng.uniform(np.log(0.75), np.log(60), n)), rng.normal(size=(3, n))
    t = rng.uniform(0, 50, n)
    X = np.vstack([t, r * u / np.sqrt((u ** 2).sum(0))])
    X[1] = X[1] / np.sqrt(1 / (1 - v * v)) + v * t                       # from 0.75 M, the cut-out, to 60 M around the hole, at times from 0 to 50 M
    ok = True

    def tell(what, size, limit):
        nonlocal ok
        ok &= bool(size < limit)
        print(f"{'ok ' if size < limit else 'BAD'} {what}: {size:.1e} (limit {limit:.0e})")
    up, G = christoffel(X, v)
    d = derivative(X, v)
    tell("harmonic: g^bc Gamma^a_bc", abs(np.einsum("bcn,abcn->an", up, G)).max(), 1e-12)
    R = ricci(X, v)
    tell("vacuum: every component of the Ricci tensor", abs(R).max(), 1e-8)
    g = metric(X, v)
    E = R - 0.5 * g * np.einsum("abn,abn->n", up, R)
    q = split(X, v)
    normal = np.vstack([np.ones(n)[None], -q["shift"]]) / q["lapse"]
    tell("  Hamiltonian constraint 2 G_ab n^a n^b", abs(2 * np.einsum("abn,an,bn->n", E, normal, normal)).max(), 1e-8)
    tell("  momentum constraint G_ib n^b", abs(np.einsum("abn,bn->an", E, normal)[1:]).max(), 1e-8)
    tell("it moves without change: d_t g + v d_x g", abs(d[0] + v * d[1]).max(), 1e-12)
    tell("  time derivative against differences in time", abs(d[0] - change(lambda Y: metric(Y, v), X)[0]).max(), 1e-9)
    if v:
        print(f"    (largest time derivative {abs(d[0]).max():.1e}: what an unmoving start would leave out)")
    for t in (0.0, 37.0):
        X, weight, a, b = horizon(v, t)
        g = metric(X, v)[1:, 1:]
        aa, bb, ab = (np.einsum("ijn,in,jn->n", g, p, q) for p, q in ((a, a), (b, b), (a, b)))
        area = (np.sqrt(aa * bb - ab ** 2) * weight).sum()
        tell(f"horizon at t = {t:.0f}: expansion on w^2 (x - v t)^2 + y^2 + z^2 = 1", abs(expansion(X, v)).max(), 1e-8)
        tell("  its area against 16 pi", abs(area / (16 * np.pi) - 1), 1e-10)
    return 0 if ok else 1


if __name__ == "__main__":
    speeds = [float(sys.argv[1])] if len(sys.argv) > 1 else [0.0, 0.1]
    bad = 0
    for v in speeds:
        print(f"speed {v}")
        bad |= main(v)
    print("the exact solution is what the plan says" if not bad else "SOMETHING IS WRONG")
    sys.exit(bad)
