"""The linearised radial operator with its outer edges, its eigenvalues, and the evolution of a small error. See PLAN.md."""
import numpy as np
from equations import *

DAMPING = {                       # name: gamma_0(r), gamma_2(r), rho (M = 1)
    "D1": (lambda r: 1 + 0 * r, lambda r: 1 + 0 * r, 0.0),
    "D2": (lambda r: 2 * np.exp(-(r / 7) ** 2) + 0.001,) * 2 + (0.0,),
    "D3": (lambda r: 0.1 + 0 * r, lambda r: 1 + 0 * r, 0.0),
    "D2rho": (lambda r: 2 * np.exp(-(r / 7) ** 2) + 0.001,) * 2 + (2.0,),
}


def weights(z, x, m):
    """Finite-difference weights at z on the points x for derivatives 0..m (Fornberg 1988)."""
    n = len(x)
    c = np.zeros((n, m + 1)); c[0, 0] = 1
    c1, c4 = 1.0, x[0] - z
    for i in range(1, n):
        mn, c2, c5, c4 = min(i, m), 1.0, c4, x[i] - z
        for j in range(i):
            c3 = x[i] - x[j]; c2 *= c3
            if j == i - 1:
                for k in range(mn, 0, -1):
                    c[i, k] = c1 * (k * c[i - 1, k - 1] - c5 * c[i - 1, k]) / c2
                c[i, 0] = -c1 * c5 * c[i - 1, 0] / c2
            for k in range(mn, 0, -1):
                c[j, k] = (c4 * c[j, k] - k * c[j, k - 1]) / c3
            c[j, 0] = c4 * c[j, 0] / c3
        c1 = c2
    return c


class Cheb:
    """Chebyshev collocation, N intervals; the last point is the outer edge."""

    def __init__(s, N, a, b):
        x = -np.cos(np.pi * np.arange(N + 1) / N)
        c = np.ones(N + 1); c[0] = c[-1] = 2; c *= (-1.0) ** np.arange(N + 1)
        X = x[:, None] - x[None]
        D = np.outer(c, 1 / c) / (X + np.eye(N + 1))
        D -= np.diag(D.sum(1))
        s.r, s.D = a + (b - a) * (x + 1) / 2, D * 2 / (b - a)
        s.r[-1] = b
        s.D2, s.Dshift, s.KO, s.w = s.D @ s.D, s.D @ s.D, None, 1 / c
    held = 1

    def fine(s, R):
        d = R[:, None] - s.r[None]
        hit = np.abs(d) < 1e-13
        d[hit] = 1
        W = s.w / d
        rows = hit.any(1)
        W /= W.sum(1)[:, None]
        W[rows] = hit[rows]
        return W


class Points:
    """Centred differences of the given order on N intervals, r = a + (b - a) sinh(2x)/sinh(2), one-sided at the ends, dissipation sigma."""

    def __init__(s, N, a, b, order=4, sigma=0.1, held=3):
        n, p = N + 1, order // 2
        x = np.linspace(0, 1, n); h = 1 / N
        k = 2.0
        s.r = a + (b - a) * np.sinh(k * x) / np.sinh(k); s.r[-1] = b
        r1, r2 = (b - a) * k * np.cosh(k * x) / np.sinh(k), (b - a) * k * k * np.sinh(k * x) / np.sinh(k)
        D, E = np.zeros((n, n)), np.zeros((n, n))
        for i in range(n):
            for A, m, width in ((D, 1, order + 1), (E, 2, order + 1 if p <= i < n - p else order + 2)):
                lo = min(max(i - p, 0), n - width)
                A[i, lo:lo + width] = weights(0.0, np.arange(lo, lo + width) - float(i), m)[:, m] / h**m
        s.D = D / r1[:, None]
        s.D2 = E / r1[:, None] ** 2 - D * (r2 / r1**3)[:, None]
        s.Dshift = s.D @ s.D
        s.held = held
        s.KO = np.zeros((n, n))
        q = p + 1
        c = np.array([1.0])
        for _ in range(2 * q):
            c = np.convolve(c, [1, -1])
        for i in range(q, n - q):
            s.KO[i, i - q:i + q + 1] = -(-1) ** q * sigma / 4**q * c / (h * r1[i])

    def fine(s, R):
        W = np.zeros((len(R), len(s.r)))
        for k, z in enumerate(R):
            i = min(max(np.searchsorted(s.r, z) - 3, 0), len(s.r) - 6)
            W[k, i:i + 6] = weights(z, s.r[i:i + 6], 0)[:, 0]
        return W


class Case:
    """Matrix L of d_t y = L y; the fields at all points are T y."""

    def __init__(s, grid, edge, damping="D1", M=1.0, both_ends=False, g2=None):
        r, n = grid.r, len(grid.r)
        a, b, rho = DAMPING[damping]
        s.grid, s.r, s.edge = grid, r, edge
        s.hole = h = Hole(r, M, a, g2 or b, rho)
        s.second = edge == "E1"
        if s.second:
            u, du, ddu = h.second()
            J, K, P = linearise(lambda *x: rhs_second(h, *x), u, du, ddu)
            sp = Split(sym(u[:, :4]))
            bb = sp.shift[:, 0] ** 2                        # the shift's part of the second difference: first difference twice
            P = np.concatenate([P, 0 * P], 2)                # no second differences of Q
            P0 = np.zeros_like(P)
            for q in range(4):
                P0[:, 4 + q, q] = -bb
            m = 8
            L = s._block(J) + s._block(K, grid.D) + s._block(P - P0, grid.D2) + s._block(P0, grid.Dshift)
            s.C = linearise(lambda *x: constraint_second(h, *x), u, du)
        else:
            u, du = h.first()
            J, K = linearise(lambda *x: rhs_first(h, *x), u, du)
            m = 14
            L = s._block(J) + s._block(K, grid.D)
            s.C = linearise(lambda x, y: constraints_first(h, x, y)[0][:, :2], u, du)
        s.m, s.n = m, n
        s.scale = np.sqrt(s._norm2(lambda R: s._exact(h, R)))
        if grid.KO is not None:
            L += np.kron(np.eye(m), grid.KO)
        T = np.eye(m * n)
        at = lambda q, i: q * n + i
        keep = np.ones(m * n, bool)
        if edge in ("E1", "E1f"):
            for i in range(n - grid.held, n):
                keep[[at(q, i) for q in range(m)]] = False
            if both_ends:
                keep[[at(q, i) for q in range(m) for i in range(grid.held)]] = False
            R, T = np.eye(m * n)[keep], np.eye(m * n)[:, keep]
        else:
            sp = Split(sym(u[-1:, :4]))
            g, N, N_r = sp.gup[0], sp.N[0], sp.shift[0, 0]
            nx, gam2, o = np.sqrt(g[0, 0]), h.g2[-1], n - 1           # n^r, gamma_2, outer point
            assert N_r > 0 and -N_r - N < 0
            if edge == "E2":                                        # keep psi and u1+; u1- and u2 zero
                R = np.eye(m * n)
                for q in range(4):
                    R[at(4 + q, o), at(8 + q, o)] = nx
                    R[at(4 + q, o), at(q, o)] = -gam2
                    T[at(4 + q, o), at(4 + q, o)] = 0.5
                    T[at(4 + q, o), at(q, o)] = gam2
                    T[at(8 + q, o), at(4 + q, o)] = 0.5 / nx
                    keep[at(8 + q, o)] = False
                keep[[at(12, o), at(13, o)]] = False
                R, T = R[keep], T[:, keep]
            else:                                                   # E3: L06 e:U1mBC, e:Z1BC, and the gauge part constant
                rows = [at(q, o) for q in range(m)]
                old = L[rows].copy()
                new = old.copy()
                W = np.zeros((m * 2, m * n))                        # u and u' at the edge
                for q in range(m):
                    W[q, at(q, o)] = 1
                    W[m + q, q * n:(q + 1) * n] = grid.D[o]
                last = Hole(r[-1:], M, a, g2 or b, rho)
                x0, x1 = last.first()

                def pieces(x, y):
                    _, F, C2, _, C4 = constraints_first(last, x, y)
                    return np.concatenate([F + nx * C2[:, 0], C4[:, 0, 1, 0, 2][:, None], C4[:, 0, 1, 1, 2][:, None]], 1)
                a0, a1 = linearise(pieces, x0, x1)
                con = np.hstack([a0[0], a1[0]]) @ W                 # c0-_a (4), and C_ijab for the two u2 (2)
                psi, t, td = sp.psi[0], sp.tu[0], sp.td[0]
                nu = np.array([0, nx, 0, 0]); nd = psi @ nu
                l, k = (t + nu) / np.sqrt(2), (t - nu) / np.sqrt(2)
                ld = psi @ l
                Pm = np.eye(4) + np.outer(td, t) - np.outer(nd, nu)  # P_a^c
                Pd, Pu = psi + np.outer(td, td) - np.outer(nd, nd), sp.up[0] + np.outer(t, t) - np.outer(nu, nu)
                S = lambda X: 0.5 * (X + np.swapaxes(X, 0, 1))
                proj = 0.5 * np.einsum('ab,cd->abcd', Pd, Pu) - 2 * S(np.einsum('a,bc,d->abcd', ld, Pm, k)) + np.einsum('a,b,c,d->abcd', ld, ld, k, k)
                proj = 0.5 * (proj + np.swapaxes(proj, 2, 3))
                inject = np.sqrt(2) * (N + nd[1:] @ sp.shift[0]) * (S(np.einsum('a,bc->abc', ld, Pm)) - 0.5 * np.einsum('ab,c->abc', Pd, l) - 0.5 * np.einsum('a,b,c->abc', ld, ld, k))
                s.projector = proj
                um = np.stack([old[4 + q] - nx * old[8 + q] - gam2 * old[q] for q in range(4)])
                up = np.stack([old[4 + q] + nx * old[8 + q] - gam2 * old[q] for q in range(4)])
                full = np.einsum('abcd,qcd,qj->abj', proj, B2, um) + np.einsum('abc,cj->abj', inject, con[:4])
                um = np.stack([full[0, 0], full[0, 1], full[1, 1], full[2, 2]])
                new[4:8] = 0.5 * (up + um) + gam2 * old[:4]
                new[8:12] = (up - um) / (2 * nx)
                new[12:14] = old[12:14] - nd[1] * N_r * nx * con[4:6]
                L[rows] = new
                R = np.eye(m * n)
        s.L, s.T, s.R = R @ L @ T, T, R

    def _block(s, A, D=None):
        """(n, out, in) pointwise matrices, times the differences D, as a matrix on field-by-field vectors."""
        n, o, i = A.shape
        B, k = np.zeros((o * n, i * n)), np.arange(n)
        for p, q in np.argwhere(np.abs(A).max(0) > 0):
            if D is None:
                B[p * n + k, q * n + k] = A[:, p, q]
            else:
                B[p * n:(p + 1) * n, q * n:(q + 1) * n] = A[:, p, q][:, None] * D
        return B

    @staticmethod
    def _exact(h, R):
        return h.metric(R)[1], h.metric(R)[0]

    def _norm2(s, f=None, inner=2.1, R=None):
        R = np.linspace(inner, s.r[-1], 2000)
        d, q = f(R)
        return np.trapezoid(R**2 * s.gradient2(d, q, R), R)

    @staticmethod
    def gradient2(d, q, r):
        """Sum over Cartesian components of |d_i psi_ab|^2."""
        a = np.abs(d) ** 2
        return a[:, 0] + 2 * a[:, 1] + a[:, 2] + 2 * a[:, 3] + (4 * np.abs(q[:, 1]) ** 2 + 4 * np.abs(q[:, 2] - q[:, 3]) ** 2) / r**2

    def measures(s, y, inner=2.1):
        """Error of the metric and constraint, as Roemer's check; kappa; the radii of PLAN.md."""
        if not hasattr(s, "_W"):
            s._R = np.linspace(s.r[0], s.r[-1], 3000); s._W = s.grid.fine(s._R)
        R, W = s._R, s._W
        u = (s.T @ y).reshape(s.m, s.n).T
        du = s.grid.D @ u
        c = np.einsum('nij,nj->ni', s.C[0], u) + np.einsum('nij,nj->ni', s.C[1], du)
        q, d, c = W @ u[:, :4], W @ du[:, :4], W @ c
        e2 = np.abs(q[:, 0]) ** 2 + 2 * np.abs(q[:, 1]) ** 2 + np.abs(q[:, 2]) ** 2 + 2 * np.abs(q[:, 3]) ** 2
        c2 = (np.abs(c) ** 2).sum(1)
        out = R >= inner
        I = lambda f: np.trapezoid((R**2 * f)[out], R[out])
        cum = np.cumsum(R**2 * e2)
        return dict(metric=np.sqrt(I(e2)) / s.scale, constraint=np.sqrt(I(c2)) / s.scale, kappa=np.sqrt(I(c2) / I(s.gradient2(d, q, R))),
                    peak=R[np.argmax(e2)], half=R[np.searchsorted(cum, cum[-1] / 2)])

    def modes(s):
        w, V = np.linalg.eig(s.L)
        o = np.argsort(-w.real)
        return w[o], V[:, o]

    def start(s):
        """PLAN.md: 1e-3 exp(-(r-10)^2/2^2) in the four parts of psi, d_t psi = 0."""
        f = 1e-3 * np.exp(-((s.r - 10) / 2) ** 2)
        df = -2 * (s.r - 10) / 4 * f
        o = 0 * f
        if s.second:
            return s.R @ np.concatenate([f] * 4 + [o] * 4)
        h = 1e-40
        q0, d0 = s.hole.metric(s.r)
        q, d = q0 + 1j * h * f[:, None], d0 + 1j * h * df[:, None]
        sp = Split(sym(q))
        pi = np.imag((sp.shift[:, 0] / sp.N)[:, None] * d) / h
        phi = np.imag(grad(q, d, s.r)) / h
        return s.R @ np.concatenate([f] * 4 + [pi.T.ravel(), phi.T.ravel()])


def expm(A):
    """Matrix exponential: scaling, squaring, Pade (13, 13) (Higham 2005)."""
    b = [64764752532480000., 32382376266240000., 7771770303897600., 1187353796428800., 129060195264000., 10559470521600., 670442572800.,
         33522128640., 1323241920., 40840800., 960960., 16380., 182., 1.]
    k = max(0, int(np.ceil(np.log2(np.linalg.norm(A, 1) / 5.37))))
    A = A / 2.0**k
    I, A2 = np.eye(len(A)), A @ A
    A4 = A2 @ A2; A6 = A4 @ A2
    U = A @ (A6 @ (b[13] * A6 + b[11] * A4 + b[9] * A2) + b[7] * A6 + b[5] * A4 + b[3] * A2 + b[1] * I)
    V = A6 @ (b[12] * A6 + b[10] * A4 + b[8] * A2) + b[6] * A6 + b[4] * A4 + b[2] * A2 + b[0] * I
    X = np.linalg.solve(V - U, V + U)
    for _ in range(k):
        X = X @ X
    return X
