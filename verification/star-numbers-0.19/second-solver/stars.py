#!/usr/bin/env python3
"""Spherical static boson stars and Proca stars, G = c = mu = 1.

Written from the actions printed in arXiv:1307.4812, 2108.11995, 1508.05395,
1702.04532 (derivation in NOTES.md).  Method: two-point boundary value problem,
Gauss collocation on an adaptive mesh of polynomial elements, Newton iteration
with the frequency as an extra unknown.  Nothing is shot, so the frequency of a
thin-wall star needs no fine tuning.

Internal variables (areal radius r, N = 1 - 2m/r, g_tt = -N s^2):
  scalar (action 1307.4812, |Phi| = phi):  phi, p = phi', m, L = ln s
  Proca  (4 pi G = 1 field units):         F = f/s, E = (f' - w g)/s, m, L

Command line:
  python3 stars.py proca --omega W [--branch 1]
  python3 stars.py proca --centre A [--units 4piG|G] [--what Phi|f]
  python3 stars.py solitonic --sigma S --centre A [--convention 2108|1307] [--branch n]
      2108: S = sigma_0 and A as in 2108.11995 / 2212.08023; 1307: S = sigma_0, A = tilde phi_c of 1307.4812
  python3 stars.py mini --centre A          (tilde phi_c of 1307.4812)
  python3 stars.py massive --lam 100 --centre A   (same)
Add --coarse for the second resolution.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import argparse, sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from numpy.polynomial import legendre, chebyshev

PI = np.pi
FINE = dict(n=10, tol=1.0, decay=26.0)      # tol: elements per unit of the mesh density
COARSE = dict(n=8, tol=0.7, decay=20.0)


def lag(nodes, x):
    """Values and derivatives at x of the Lagrange basis on nodes."""
    c = np.linalg.inv(chebyshev.chebvander(nodes, len(nodes) - 1))
    V = chebyshev.chebvander(x, len(nodes) - 1)
    dV = np.stack([chebyshev.chebval(x, chebyshev.chebder(np.eye(len(nodes))[k]))
                   if k else 0 * x for k in range(len(nodes))], axis=1)
    return V @ c, dV @ c


class Scalar:
    name = "scalar"
    def __init__(s, kind, sigma=None, lam=0.0):
        s.kind, s.sigma, s.lam = kind, sigma, lam      # sigma: sigma_0 of 1307.4812

    def V(s, X):
        if s.kind == "solitonic":
            return X * (1 - 2 * X / s.sigma**2)**2
        return X + 0.5 * s.lam * X * X

    def U(s, X):
        if s.kind == "solitonic":
            q = 2 * X / s.sigma**2
            return (1 - q) * (1 - 3 * q)
        return 1 + s.lam * X

    def rhs(s, r, y, w):
        ph, p, m, L = y
        N = 1 - 2 * m / r
        X = ph * ph
        W2 = w * w * np.exp(-2 * L)
        kin = W2 * X / N
        mp = 4 * PI * r * r * (kin + N * p * p + s.V(X))
        Lp = 8 * PI * r * (kin / N + p * p)
        Np = 2 * m / r**2 - 2 * mp / r
        pp = ((s.U(X) - W2 / N) * ph - p * (2 * N / r + Np + N * Lp)) / N
        return [p, pp, mp, Lp]

    odd = 1                    # variable that vanishes at the centre

    def robin(s, r, y, w):     # decaying solution at the edge
        k = np.sqrt(1 - w * w)
        return y[1] + (k + 1 / r) * y[0]

    def charge(s, r, y, w):
        ph, p, m, L = y
        return 8 * PI * w * r * r * ph * ph / ((1 - 2 * m / r) * np.exp(L))


class Proca:
    name = "proca"
    kind = "proca"
    def rhs(s, r, y, w):
        F, E, m, L = y
        N = 1 - 2 * m / r
        W2 = w * w * np.exp(-2 * L)
        S = (W2 * E * E + F * F) / N
        Lp = r * S / N
        return [E * (1 - W2 / N) - F * Lp, F / N - 2 * E / r,
                r * r * 0.5 * (E * E + S), Lp]
    odd = 1

    def robin(s, r, y, w):
        # flat tail: E ~ d/dr(e^{-kr}/r), f = E' + 2E/r = k^2 e^{-kr}/r up to sign
        k = np.sqrt(1 - w * w)
        return y[0] * (k + 1 / r) + k * k * y[1]

    def charge(s, r, y, w):
        F, E, m, L = y
        return w * r * r * E * E / ((1 - 2 * m / r) * np.exp(L))


class Star:
    def __init__(s, eq, x, Y, w, n):
        s.eq, s.x, s.Y, s.w, s.n = eq, x, Y, w, n

    @property
    def M(s): return s.Y[2, -1]
    @property
    def c(s): return s.Y[0, 0]
    @property
    def L0(s): return s.Y[3, 0]

    def q(s): return np.array([np.log(abs(s.c)), s.w, np.log(s.M)])

    def nodes(s):
        z = -np.cos(PI * np.arange(s.n + 1) / s.n)
        z[0], z[-1] = -1, 1
        return z

    def at(s, r):
        """Interpolate the solution at radii r (tail continued by its decay law)."""
        r = np.atleast_1d(np.asarray(r, float))
        i = np.clip(np.searchsorted(s.x, r, side="right") - 1, 0, len(s.x) - 2)
        z = 2 * (np.minimum(r, s.x[-1]) - s.x[i]) / (s.x[i + 1] - s.x[i]) - 1
        P, _ = lag(s.nodes(), z)
        idx = i[:, None] * s.n + np.arange(s.n + 1)
        out = np.einsum("jk,vjk->vj", P, s.Y[:, idx])
        o = r > s.x[-1]
        if o.any():
            k = np.sqrt(1 - s.w**2)
            out[:2, o] *= np.exp(-k * (r[o] - s.x[-1])) * s.x[-1] / r[o]
        return out

    def Q(s):
        g, wt = legendre.leggauss(s.n)
        h = np.diff(s.x)
        r = s.x[:-1, None] + h[:, None] * (g + 1) / 2
        P, _ = lag(s.nodes(), g)
        idx = np.arange(len(h))[:, None] * s.n + np.arange(s.n + 1)
        y = np.einsum("jk,vik->vij", P, s.Y[:, idx])
        return float(np.sum(s.eq.charge(r, y, s.w) * wt * h[:, None] / 2))

    def radius(s, frac=0.99):
        from scipy.optimize import brentq
        m = s.Y[2, ::s.n]
        i = np.searchsorted(m, frac * s.M)
        return brentq(lambda r: s.at(r)[2, 0] - frac * s.M, s.x[i - 1], s.x[i], xtol=1e-13)

    def light_rings(s):
        """Areal radii of circular null orbits: r d/dr ln(-g_tt) = 2."""
        from scipy.optimize import brentq
        def f(r):
            r = np.atleast_1d(r); y = s.at(r); d = s.eq.rhs(r, y, s.w)
            m, N = y[2], 1 - 2 * y[2] / r
            return r * ((2 * m / r**2 - 2 * d[2] / r) / N + 2 * d[3]) - 2
        r = np.linspace(s.x[:-1], s.x[1:], 9)[1:].T.ravel()
        r = np.unique(r); v = f(r)
        return [brentq(lambda q: f(q)[0], r[i], r[i + 1], xtol=1e-15, rtol=1e-13)
                for i in range(len(r) - 1) if v[i] * v[i + 1] < 0]

    def zeros(s):
        """Nodes of phi (scalar) or of E, i.e. of g (Proca), noise excluded."""
        v = s.Y[0] if s.eq.name == "scalar" else s.Y[1]
        v = v[np.abs(v) > 1e-7 * np.abs(v).max()]
        return int(np.sum(v[1:] * v[:-1] < 0))


def mesh(st, opt):
    """Equidistribute a density: log scale around the core + variation of the fields."""
    k = np.sqrt(1 - st.w**2)
    # matter radius from the mass function, then a tail long enough for the decay
    m = st.Y[2, ::st.n]
    r999 = st.x[min(np.searchsorted(m, 0.999 * st.M), len(m) - 1)]
    R = r999 + opt["decay"] / k
    r = np.unique(np.concatenate([np.linspace(0, R, 3000),
                                  np.linspace(st.x[:-1], st.x[1:], 12).ravel()]))
    r = r[r <= R]
    y = st.at(r)
    dr = np.diff(r)
    # core scale from the central energy density
    f = st.eq.rhs(np.array([1e-6 * r[1]]), st.Y[:, :1], st.w)
    m3 = f[2][0] / (1e-6 * r[1])**2
    rc = min(1.0, 0.5 / np.sqrt(abs(m3)))
    d = 2.2 / (0.5 * (r[1:] + r[:-1]) + rc)
    d = d + 0.45 * (1 + k)
    sc = np.abs(y).max(axis=1)
    a = np.abs(np.diff(y, axis=1)) / dr
    d = d + 6 * a[0] / sc[0] + 6 * a[1] / sc[1] + 2 * a[3]
    N = 1 - 2 * y[2, 1:] / r[1:]
    d = d + 2 * np.abs(np.gradient(np.log(N), r[1:]))
    # smooth the density so that neighbouring elements have similar size
    I = np.concatenate([[0], np.cumsum(d * dr)])
    ne = int(np.ceil(I[-1] * opt["tol"]))
    x = np.interp(np.linspace(0, I[-1], ne + 1), I, r)
    x[0], x[-1] = 0, R
    for _ in range(3):
        x[1:-1] = 0.25 * x[:-2] + 0.5 * x[1:-1] + 0.25 * x[2:]
    return x


def remesh(st, opt):
    x = mesh(st, opt)
    n = opt["n"]
    z = -np.cos(PI * np.arange(n + 1) / n)
    r = (x[:-1, None] + np.diff(x)[:, None] * (z[:-1] + 1) / 2).ravel()
    r = np.append(r, x[-1])
    Y = st.at(r)
    Y[1, 0] = Y[2, 0] = 0
    return Star(st.eq, x, Y, st.w, n)


def newton(st, a, b, maxit=40, tol=1e-11, verbose=False):
    """Solve with the constraint a . (ln centre, w, ln M) = b."""
    eq, x, n = st.eq, st.x, st.n
    ne = len(x) - 1
    h = np.diff(x)
    g, _ = legendre.leggauss(n)
    P, D = lag(st.nodes(), g)
    r = x[:-1, None] + h[:, None] * (g + 1) / 2
    idx = np.arange(ne)[:, None] * n + np.arange(n + 1)
    npt = ne * n + 1
    Y, w = st.Y.copy(), st.w
    nv, N = 4, 4 * npt + 1
    a = np.asarray(a, float)

    def residual(Y, w):
        with np.errstate(all="ignore"):
            y = np.einsum("jk,vik->vij", P, Y[:, idx])
            dy = np.einsum("jk,vik->vij", D, Y[:, idx]) * (2 / h)[None, :, None]
            f = np.array(eq.rhs(r, y, w))
            res = (dy - f) * (h / 2)[None, :, None]
            bc = np.array([Y[1, 0], Y[2, 0], Y[3, -1], eq.robin(x[-1], Y[:, -1], w),
                           a @ [np.log(abs(Y[0, 0])), w, np.log(Y[2, -1])] - b])
        return y, res, bc

    y, res, bc = residual(Y, w)
    eps = 1e-30
    rows0 = np.arange(ne)[:, None, None] * n * nv + np.arange(n)[None, :, None] * nv
    last = None
    for it in range(maxit):
        # Jacobian by complex step (exact to rounding)
        J = np.empty((nv, nv, ne, n))
        for v in range(nv):
            yc = y.astype(complex); yc[v] += 1j * eps
            J[:, v] = np.imag(np.array(eq.rhs(r, yc, w))) / eps
        Jw = np.imag(np.array(eq.rhs(r, y, w + 1j * eps))) / eps
        ii, jj, vv = [], [], []
        for e in range(nv):
            for v in range(nv):
                blk = -J[e, v][:, :, None] * P[None] * (h / 2)[:, None, None]
                if e == v:
                    blk = blk + D[None]
                ii.append(np.broadcast_to(rows0 + e, blk.shape).ravel())
                jj.append(np.broadcast_to(idx[:, None, :] * nv + v, blk.shape).ravel())
                vv.append(blk.ravel())
            ii.append((rows0[:, :, 0] + e).ravel())
            jj.append(np.full(ne * n, N - 1))
            vv.append((-Jw[e] * (h / 2)[:, None]).ravel())
        B = ne * n * nv
        e0 = lambda v: v
        eN = lambda v: (npt - 1) * nv + v
        k = np.sqrt(1 - w * w)
        rb = []
        for v in range(4):
            yc = Y[:, -1].astype(complex); yc[v] += 1j * eps
            rb.append(np.imag(eq.robin(x[-1], yc, w)) / eps)
        rw = np.imag(eq.robin(x[-1], Y[:, -1], w + 1j * eps)) / eps
        ent = [(0, e0(1), 1.), (1, e0(2), 1.), (2, eN(3), 1.)] + \
              [(3, eN(v), rb[v]) for v in range(4)] + [(3, N - 1, rw)] + \
              [(4, e0(0), a[0] / Y[0, 0]), (4, N - 1, a[1]), (4, eN(2), a[2] / Y[2, -1])]
        ii.append(np.array([B + t[0] for t in ent])); jj.append(np.array([t[1] for t in ent]))
        vv.append(np.array([t[2] for t in ent]))
        A = sp.csc_matrix((np.concatenate(vv), (np.concatenate(ii), np.concatenate(jj))), (N, N))
        rhsv = -np.concatenate([res.transpose(1, 2, 0).ravel(), bc])
        try:
            dx = spla.splu(A).solve(rhsv)
        except RuntimeError:
            return None
        dY = dx[:-1].reshape(npt, nv).T
        sc = np.abs(Y).max(axis=1); sc[3] = max(1, sc[3])
        size = max(np.max(np.abs(dY).max(axis=1) / sc), abs(dx[-1]))
        if not np.isfinite(size):
            return None
        lamb = min(1.0, 0.5 / size)
        old = np.sqrt(np.sum(res**2) + np.sum(bc**2))
        while True:
            Y1, w1 = Y + lamb * dY, w + lamb * dx[-1]
            ok = 0 < w1 < 1 and Y1[2, -1] > 0 and Y1[0, 0] > 0
            if ok:
                y1, res1, bc1 = residual(Y1, w1)
                nw = np.sqrt(np.sum(res1**2) + np.sum(bc1**2))
                ok = np.isfinite(nw) and np.min(1 - 2 * y1[2] / r) > 0 and \
                     (nw < 1.5 * old or size < 1e-6)
            if ok:
                break
            lamb /= 2
            if lamb < 1e-3:
                return None
        Y, w, y, res, bc = Y1, w1, y1, res1, bc1
        if verbose:
            print(it, size, lamb, nw, w, Y[2, -1])
        if size < tol or (last is not None and size < 1e-8 and size > 0.3 * last):
            return Star(eq, x, Y, w, n)
        last = size
    return None


def solve(st, a, b, opt=FINE, passes=2):
    """Newton, then remesh to the new solution and repeat."""
    for _ in range(passes):
        st = remesh(st, opt)
        st = newton(st, a, b)
        if st is None:
            return None
    return st


def guess(eq, c, w, scale):
    """Crude start: smooth bump, metric functions integrated from it."""
    k = np.sqrt(1 - w * w)
    n, x = 8, np.concatenate([[0], np.linspace(0.3, 12, 40), np.linspace(13, 12 + 20 / k, 40)])
    st = Star(eq, x, None, w, n)
    z = st.nodes()
    r = np.append((x[:-1, None] + np.diff(x)[:, None] * (z[:-1] + 1) / 2).ravel(), x[-1])
    b = 1 / np.cosh(r / scale)
    if eq.name == "scalar":
        Y0, Y1 = c * b, -c * b * np.tanh(r / scale) / scale
    else:
        Y1 = c * r / 3 * b
        Y0 = np.gradient(Y1, r) + 2 * Y1 / np.maximum(r, 1e-9); Y0[0] = c
    m, L = np.zeros_like(r), np.zeros_like(r)
    for i in range(1, len(r)):
        f = eq.rhs(np.array([r[i]]), np.array([[Y0[i]], [Y1[i]], [m[i - 1]], [L[i - 1]]]), w)
        m[i] = m[i - 1] + f[2][0] * (r[i] - r[i - 1]); L[i] = L[i - 1] + f[3][0] * (r[i] - r[i - 1])
    st.Y = np.array([Y0, Y1, m, L - L[-1]])
    return st


def start(eq, opt=FINE):
    if eq.name == "proca":
        tries = [(c, w, sc) for c in (0.15, 0.1, 0.25) for w in (0.92, 0.88) for sc in (2.5, 4, 1.7)]
    else:
        tries = [(c, w, sc) for c in (0.03, 0.02, 0.05) for w in (0.93, 0.9) for sc in (5, 3.5, 7)]
        if eq.kind == "solitonic":
            tries = [(eq.sigma * u, 0.98, sc) for u in (0.05, 0.1, .2) for sc in (6, 10, 4)]
    for c, w, sc in tries:
        st = newton(guess(eq, c, w, sc), [1, 0, 0], np.log(c), maxit=60)
        if st is not None and st.zeros() == 0:
            st = solve(st, [1, 0, 0], np.log(c), opt)
            if st is not None and st.zeros() == 0:
                return st
    raise RuntimeError("no start found")


WT = np.array([1.0, 6.0, 1.0])       # weights of (ln centre, w, ln M) in the arc length


def follow(st, direction, ds=0.05, dsmax=0.08, opt=FINE, stop=lambda s: False, nmax=5000, log=None):
    """Pseudo-arclength continuation in the space (ln centre, w, ln M).
    direction: sign of the first change of ln centre."""
    out = [st]
    d = 0.01 * direction
    s1 = solve(st, [1, 0, 0], st.q()[0] + d, opt, 1)
    t = (s1.q() - st.q()) * WT
    t /= np.linalg.norm(t)
    prev = st
    while len(out) < nmax and not stop(out[-1]):
        cur = out[-1]
        a = t * WT
        # predictor by linear extrapolation on the present mesh
        b = a @ cur.q() + ds
        new = solve(cur, a, b, opt, 1)
        good = new is not None and new.zeros() == 0
        if good:
            tn = (new.q() - cur.q()) * WT
            dist = np.linalg.norm(tn)
            tn /= dist
            good = tn @ t > 0.9 and dist < 1.6 * ds
        if not good:
            ds /= 2
            if ds < 0.01:
                # sharp turn: replace the secant by the local direction of the family
                tiny = solve(cur, a, a @ cur.q() + 1e-4, opt, 1)
                base = solve(cur, a, a @ cur.q(), opt, 1)
                if tiny is not None and base is not None:
                    u = (tiny.q() - base.q()) * WT
                    t = u / np.linalg.norm(u)
            if ds < 1e-5:
                print("continuation stopped at", cur.q(), file=sys.stderr)
                break
            continue
        if log:
            log(new)
        if tn @ t > 0.99:
            ds = min(ds * 1.4, dsmax)
        t = tn
        out.append(new)
    return out


def crossings(fam, k, val, opt=FINE):
    """All stars of a family with q[k] = val (k: 0 ln centre, 1 w, 2 ln M)."""
    a = np.eye(3)[k]
    res = []
    for s, u in zip(fam[:-1], fam[1:]):
        p, q = s.q()[k] - val, u.q()[k] - val
        if p == 0 or p * q < 0:
            st = solve(s if abs(p) < abs(q) else u, a, val, opt)
            if st is not None:
                res.append(st)
    return res


def best(fam, dist, opt=FINE):
    """Local minima along the family of dist(star), refined in arc length."""
    from scipy.optimize import minimize_scalar
    v = np.array([dist(s) for s in fam])
    res = []
    for i in range(1, len(fam) - 1):
        if v[i] <= v[i - 1] and v[i] < v[i + 1]:
            lo, hi = fam[i - 1], fam[i + 1]
            a = (hi.q() - lo.q()) * WT**2
            A, B = a @ lo.q(), a @ hi.q()
            cache = {}
            def f(b):
                cache[b] = solve(fam[i], a, b, opt)
                return dist(cache[b]) if cache[b] is not None else 1e9
            o = minimize_scalar(f, bounds=(A, B), method="bounded",
                                options=dict(xatol=1e-9 * abs(B - A) + 1e-13, maxiter=80))
            res.append((o.fun, cache[o.x], a, o.x))
    return res


# ---------------------------------------------------------------- command line
def show(st):
    eq = st.eq
    print("omega  %.10f" % st.w)
    print("M      %.10f" % st.M)
    print("Q      %.10f" % st.Q())
    print("r99    %.10f" % st.radius())
    lr = st.light_rings()
    if lr:
        print("light rings r/M  " + "  ".join("%.10f" % (x / st.M) for x in lr))
    s0 = np.exp(st.L0)
    if eq.name == "proca":
        print("central f/lapse (|n.A|), 4 pi G = 1 units   %.10g" % st.c)
        print("central f = A_t,          4 pi G = 1 units   %.10g" % (st.c * s0))
        print("central f/lapse (|n.A|), G = 1 units        %.10g" % (st.c / np.sqrt(4 * PI)))
        print("central f = A_t,          G = 1 units        %.10g" % (st.c * s0 / np.sqrt(4 * PI)))
    else:
        print("central |Phi| (1307.4812)      %.10f" % st.c)
        print("central A = sqrt2 |Phi| (2108) %.10f" % (st.c * np.sqrt(2)))
        if eq.kind == "solitonic":
            L = np.sqrt(8 * PI) * eq.sigma
            print("1307.4812 units: phi_c %.10f omega %.10f M %.10f R %.10f" %
                  (st.c * np.sqrt(2) / eq.sigma, st.w / L, st.M * L, st.radius() * L))
    print("central lapse %.10g   nodes %d" % (s0, st.zeros()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("kind", choices=["proca", "solitonic", "mini", "massive"])
    ap.add_argument("--omega", type=float)
    ap.add_argument("--branch", type=int, default=None,
                    help="proca --omega: default 1; solitonic: default all stars with this centre")
    ap.add_argument("--centre", type=float)
    ap.add_argument("--sigma", type=float)
    ap.add_argument("--lam", type=float, default=100.0)
    ap.add_argument("--units", default="4piG", choices=["4piG", "G"])
    ap.add_argument("--what", default="Phi", choices=["Phi", "f"])
    ap.add_argument("--convention", default="2108", choices=["2108", "1307"])
    ap.add_argument("--coarse", action="store_true")
    o = ap.parse_args()
    opt = COARSE if o.coarse else FINE
    if o.branch is None:
        o.branch = 1 if o.kind == 'proca' else 0
    if o.kind == "proca":
        eq = Proca()
        if o.omega is None and o.centre is None:
            ap.error("give --omega or --centre")
        fac = np.sqrt(4 * PI) if o.units == "G" else 1.0
        cen = lambda s: s.c * (np.exp(s.L0) if o.what == "f" else 1)
        st = start(eq, opt)
        if o.omega is not None:
            # branch n: the n-th star with this frequency, counted from the vacuum
            low = follow(st, -1, opt=opt, stop=lambda s: s.w > max(o.omega, 0.9) + 0.2 * (1 - max(o.omega, 0.9)))
            fam = low[::-1]
            if o.branch > 1 or o.omega < fam[-1].w:
                cnt = lambda f: sum((p.w - o.omega) * (q.w - o.omega) < 0 for p, q in zip(f[:-1], f[1:]))
                up = [fam[-1]]
                def lg(s): up.append(s)
                follow(st, 1, opt=opt, log=lg, stop=lambda s: cnt(fam[:-1] + up) >= o.branch or s.c > 1e6)
                fam = fam[:-1] + up
            r = crossings(fam, 1, o.omega, opt)
            if len(r) < o.branch:
                sys.exit("no such star: only %d with this frequency" % len(r))
            show(r[o.branch - 1])
        else:
            tgt = o.centre * fac
            g = lambda s: np.log(cen(s) / tgt)
            fam = follow(st, 1 if g(st) < 0 else -1, opt=opt, stop=lambda s: g(s) * g(st) <= 0 or s.c > 1e6)
            if o.what == "Phi":
                show(solve(fam[-1], [1, 0, 0], np.log(tgt), opt))
            else:
                from scipy.optimize import brentq
                p = fam[-2].q()[0], fam[-1].q()[0]
                u = brentq(lambda v: g(solve(fam[-1], [1, 0, 0], v, opt)), *p, xtol=1e-13)
                show(solve(fam[-1], [1, 0, 0], u, opt))
        return
    if o.centre is None:
        ap.error("give --centre")
    if o.kind == "solitonic":
        if o.sigma is None:
            ap.error("give --sigma")
        if o.convention == "2108":
            eq, c = Scalar("solitonic", o.sigma / np.sqrt(2)), o.centre / np.sqrt(2)   # phi = sqrt2 Phi
        else:
            eq, c = Scalar("solitonic", o.sigma), o.centre * o.sigma / np.sqrt(2)
    elif o.kind == "mini":
        eq, c = Scalar("mini"), o.centre / np.sqrt(4 * PI)
    else:
        eq, c = Scalar("massive", lam=8 * PI * o.lam), o.centre / np.sqrt(8 * PI)
    st = start(eq, opt)
    if o.kind != "solitonic":
        d = 1 if st.c < c else -1
        fam = follow(st, d, opt=opt, stop=lambda s: (s.c - c) * d >= 0)
        return show(solve(fam[-1], [1, 0, 0], np.log(c), opt))
    # the central amplitude is not monotonic along a solitonic family: list every star
    # with this centre, counted from the vacuum, up to three times that amplitude
    fam = follow(st, -1, opt=opt, stop=lambda s: s.c < c or s.c < 0.02 * eq.sigma)[::-1]
    fam += follow(st, 1, opt=opt, stop=lambda s: s.c > max(3 * c, 1.5 * eq.sigma))[1:]
    r = crossings(fam, 0, np.log(c), opt)
    for i, t in enumerate(r):
        if o.branch == 0 or o.branch == i + 1:
            print("--- star %d of %d with this centre" % (i + 1, len(r)))
            show(t)


if __name__ == "__main__":
    main()
