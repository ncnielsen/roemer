"""Z4c linearised about flat space on a cube, one octant by symmetry, with the outer conditions to compare (plan, section 8, part "Cube").

22 fields: phi = chi - 1, a = alpha - 1, K = K-hat, T = Theta, b_i = beta^i, G_i = Gamma-tilde^i, h_ij = gamma-tilde - delta, A_ij = A-tilde."""
import numpy as np
import scipy.sparse as sp
from forms import Form, assemble
from ops import Line

PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
NAMES = ["phi", "a", "K", "T"] + [f"b{i}" for i in range(3)] + [f"G{i}" for i in range(3)] \
    + [f"h{i}{j}" for i, j in PAIRS] + [f"A{i}{j}" for i, j in PAIRS]
MU, ETA, KO = 0.75, 2.0, 0.1


def parity(name):
    p = [1, 1, 1]
    for c in name[1:]:
        if c.isdigit():
            p[int(c)] *= -1
    return p


class Cube:
    def __init__(self, n, length, family="sbp"):
        self.n, self.ln = n, Line(n, length, family)
        self.h, self.npts = self.ln.h, n**3
        x = self.ln.x
        self.x = [q.ravel() for q in np.meshgrid(x, x, x, indexing="ij")]
        self.r = np.sqrt(sum(q**2 for q in self.x))
        self.nr = [q / self.r for q in self.x]
        self.face = [(q > x[-1] - 0.5 * self.h) for q in self.x]
        self.cache = {}

    def op(self, kind, axes, par):
        """Derivative along axes = (i,) or (i, j) of a field of parity par, as a matrix on the octant."""
        key = (kind, tuple(sorted(axes)), tuple(par))
        if key not in self.cache:
            l, m = self.ln, [self.ln.I] * 3
            if len(axes) == 2 and axes[0] == axes[1]:
                m[axes[0]] = l.d2[par[axes[0]]]
            else:
                for i in axes:
                    m[i] = getattr(l, kind)[par[i]]
            self.cache[key] = sp.kron(sp.kron(m[0], m[1]), m[2], format="csr")
        return self.cache[key]

    def f(self, name):
        return Form({name: sp.identity(self.npts, format="csr")})

    def d(self, name, *axes):
        return Form({name: self.op("d1", axes, parity(name))})

    def ko(self, name, kind):
        return Form({name: sum(self.op(kind, (i,), parity(name)) for i in range(3)).tocsr()})

    def grad(self, form, par, i):
        """First derivative of an expression of parity par."""
        return form.left(self.op("d1", (i,), par))


def sym(s, i, j):
    return s + str(min(i, j)) + str(max(i, j))


def trace_free(e):
    tr = e[0, 0] + e[1, 1] + e[2, 2]
    return {p: e[p] - (1 / 3) * tr if p[0] == p[1] else e[p] for p in PAIRS}


def equations(c):
    """The bulk right-hand sides and the constraints."""
    f, d, R = c.f, c.d, range(3)
    lap = lambda k: d(k, 0, 0) + d(k, 1, 1) + d(k, 2, 2)
    total = lambda q: q[0] + q[1] + q[2]
    divb, divG = total([d(f"b{i}", i) for i in R]), total([d(f"G{i}", i) for i in R])
    rhs = {
        "phi": (2 / 3) * (f("K") + 2 * f("T") - divb),
        "a": -2 * f("K"),
        "K": -lap("a"),
        "T": 0.5 * divG + lap("phi"),
    }
    for i in R:
        rhs[f"b{i}"] = MU * f(f"G{i}") - ETA * f(f"b{i}")
        rhs[f"G{i}"] = lap(f"b{i}") + (1 / 3) * total([d(f"b{j}", i, j) for j in R]) - (4 / 3) * d("K", i) - (2 / 3) * d("T", i)
    hd = trace_free({(i, j): d(f"b{i}", j) + d(f"b{j}", i) for i, j in PAIRS})
    ad = trace_free({(i, j): -d("a", i, j) - 0.5 * lap(sym("h", i, j)) + 0.5 * (d(f"G{i}", j) + d(f"G{j}", i)) + 0.5 * d("phi", i, j)
                     for i, j in PAIRS})
    for p in PAIRS:
        rhs[sym("h", *p)] = -2 * f(sym("A", *p)) + hd[p]
        rhs[sym("A", *p)] = ad[p]
    Z = [0.5 * (f(f"G{i}") - total([d(sym("h", i, j), j) for j in R])) for i in R]
    M = [total([d(sym("A", i, j), j) for j in R]) - (2 / 3) * (d("K", i) + 2 * d("T", i)) for i in R]
    H = total([total([d(sym("h", i, j), i, j) for j in R]) for i in R]) + 2 * lap("phi")
    return rhs, H, M, Z


def vec_parity(i):
    return [-1 if j == i else 1 for j in range(3)]


def build(n, length, bc, family="sbp", edge="e1", grid=None, extra=None, layer=None, kappa1=0.0):
    """bc: today, today3 (the interior's rate falls off as 1/r^3 in the band, not 1/r), B, C1, C2, D, and C3 (second round: C2 with everything along the face's own normal); edge: e1 to e5 for C1 to C3.
    E1 and E2 (specification of 0.18, sections 3 and 5): B with Gamma-tilde's two speeds, on the outermost layer (family sbp) or in today's band
    (family biased). kappa1: constraint damping, not in a replaced equation. Returns the matrix and the Cube."""
    c = grid or Cube(n, length, family)
    rhs, H, M, Z = equations(c)
    f, d, R = c.f, c.d, range(3)
    inv = 1 / c.r

    def radial(form, par):
        return sum((c.grad(form, par, i).at(c.nr[i]) for i in R), Form())

    somm = lambda k, v=1.0: (-v) * (radial(f(k), parity(k)) + f(k).at(inv))
    kind = "ko0" if bc in ("today", "today3", "E2") else "ko"
    diss = {k: KO * c.ko(k, kind) for k in NAMES}
    if extra:                                 # (strength, layers, faces): more dissipation within `layers` of at least `faces` faces
        near = sum((q > c.ln.x[-1] - (extra[1] - 0.5) * c.h).astype(float) for q in c.x)
        diss = {k: diss[k] + c.ko(k, kind).at((extra[0] - KO) * (near >= extra[2])) for k in NAMES}
    bulk = {k: rhs[k] + diss[k] for k in NAMES}
    out = dict(bulk)
    if kappa1:                                # damping: only where an equation of the interior stands
        damp = {"K": kappa1 * f("T"), "T": -2 * kappa1 * f("T"), **{f"G{i}": -4 * kappa1 * Z[i] for i in R}}
        for k in damp:
            bulk[k] = bulk[k] + damp[k]
            out[k] = bulk[k]
    if bc in ("E1", "E2"):
        band = 1 if bc == "E1" else 3
        assert family == {"E1": "sbp", "E2": "biased"}[bc]
        w = (np.indices((n, n, n)).reshape(3, -1) >= n - band).any(0).astype(float)
        keep = (lambda k: diss[k]) if bc == "E1" else (lambda k: Form())       # E2: no dissipation in the band
        vl, vt = np.sqrt(4 * MU / 3), np.sqrt(MU)
        along = sum((somm(f"G{j}").at(c.nr[j]) for j in R), Form())
        want = {"K": somm("K", np.sqrt(2)), "T": somm("T"), **{sym("A", *p): somm(sym("A", *p)) for p in PAIRS},
                **{f"G{i}": somm(f"G{i}", vt) + (vl - vt) * along.at(c.nr[i]) for i in R}}
        for k in NAMES:
            out[k] = bulk[k].at(1 - w) + (want.get(k, rhs[k]) + keep(k)).at(w)
    elif bc in ("today", "today3"):
        ix = np.indices((n, n, n)).reshape(3, -1)
        band = (ix >= n - 3).any(0)
        near = np.ravel_multi_index(np.minimum(ix, n - 4), (n, n, n))
        w = band.astype(float)
        q = np.where(band)[0]
        pick = sp.csr_matrix(((c.r[near[q]] / c.r[q]) ** (3 if bc == "today3" else 1), (q, near[q])), shape=(c.npts,) * 2)
        for k in NAMES:
            s = somm(k, np.sqrt(2) if k == "a" else 1.0)
            out[k] = bulk[k].at(1 - w) + s.at(w) + (bulk[k] - s).left(pick)
    else:
        count = sum(q.astype(float) for q in c.face)
        w = (count > 0).astype(float)
        for k, v in [("K", np.sqrt(2)), ("T", 1.0)] + [(f"G{i}", 1.0) for i in R]:
            out[k] = bulk[k].at(1 - w) + (somm(k, v) + diss[k]).at(w)
        A = {p: sym("A", *p) for p in PAIRS}
        tilde = {p: somm(A[p]) + diss[A[p]] for p in PAIRS}
        if bc == "B":
            for p in PAIRS:
                out[A[p]] = bulk[A[p]].at(1 - w) + tilde[p].at(w)
        else:
            C = [M[i] + d("T", i) + radial(Z[i], vec_parity(i)) + Z[i].at(inv) for i in R]
            if bc == "C3":
                # second round: transport of Z along each face's own normal, with the bulk's second derivatives of h
                C = [[M[i] + d("T", i) + Z[i].at(inv) + 0.5 * (d(f"G{i}", s) - sum((d(sym("h", i, j), s, j) for j in R), Form())) for i in R] for s in R]
            if bc == "C4":
                N = [q / np.sqrt(np.maximum(count, 1)) for q in (g.astype(float) for g in c.face)]
                C = [M[i] + d("T", i) + Z[i].at(inv) + sum((0.5 * (d(f"G{i}", s) - sum((d(sym("h", i, j), s, j) for j in R), Form())).at(N[s]) for s in R), Form())
                     for i in R]
            if bc == "D":
                _one_normal(c, out, bulk, diss, A, C, w, c.nr, 2.0)
            elif bc == "C4":
                _one_normal(c, out, bulk, diss, A, C, w, N, 1.0)
            else:
                _face_normals(c, out, bulk, diss, A, C, tilde, w, count, bc, edge)
    if layer:                                 # (strength, width[, gap]): constraint damping kappa_1 that rises towards the boundary
        depth = np.clip((np.max(c.x, axis=0) - (c.ln.x[-1] - layer[1])) / layer[1], 0, 1)
        kappa = layer[0] * depth**2 * (3 - 2 * depth)
        if len(layer) > 2:                    # third number: none within that many points of the edge
            kappa = kappa * (np.max(c.x, axis=0) < c.ln.x[-1] - (layer[2] - 0.5) * c.h)
        out["K"] = out["K"] + f("T").at(kappa)
        out["T"] = out["T"] - 2 * f("T").at(kappa)
        for i in R:
            out[f"G{i}"] = out[f"G{i}"] - 4 * Z[i].at(kappa)
    return assemble([out[k] for k in NAMES], NAMES, c.npts), c


def _face_normals(c, out, bulk, diss, A, C_all, tilde, w, count, bc, edge):
    """The recommendation: on every face the normal components of A follow the bulk minus C / n_s, the transverse trace-free ones a
    radiative condition; edge: e1 the faces' contributions added at edges and corners, e2 the transverse ones averaged, e3 the whole of A
    radiative there plus the constraint terms, e4 everything averaged, e5 the whole of A radiative there and no constraint terms."""
    d = c.d
    delta = {p: Form() for p in PAIRS}
    C = C_all
    single = np.where(count == 1, 1.0, 0.0)
    for s in range(3):
        on = c.face[s].astype(float)
        if not on.any():
            continue
        g = on / c.nr[s]
        if edge == "e5":
            on = on * single
            g = g * single
        if isinstance(C_all[0], list):
            C, g = C_all[s], on
        if edge == "e4":
            g = g / np.maximum(count, 1)
        t = [i for i in range(3) if i != s]
        key = lambda i, j: (min(i, j), max(i, j))
        delta[(s, s)] = delta[(s, s)] - C[s].at(g)
        for i in t:
            delta[key(s, i)] = delta[key(s, i)] - C[i].at(g)
            delta[(i, i)] = delta[(i, i)] + 0.5 * C[s].at(g)
        # transverse trace-free part of (condition - bulk)
        want = {}
        for p in [(t[0], t[0]), (t[1], t[1]), (t[0], t[1])]:
            if bc == "C1":
                want[p] = tilde[p]
            else:
                i, j = p
                want[p] = -1.0 * d(A[p], s) + 0.5 * (d(A[key(s, j)], i) + d(A[key(s, i)], j)) - d("a", i, j) + diss[A[p]]
        q = {p: want[p] - bulk[A[p]] for p in want}
        wt = {"e1": on, "e2": on / np.maximum(count, 1), "e3": on * single, "e5": on * single, "e4": on / np.maximum(count, 1)}[edge]
        half = 0.5 * (q[(t[0], t[0])] - q[(t[1], t[1])])
        delta[(t[0], t[0])] = delta[(t[0], t[0])] + half.at(wt)
        delta[(t[1], t[1])] = delta[(t[1], t[1])] - half.at(wt)
        delta[(t[0], t[1])] = delta[(t[0], t[1])] + q[(t[0], t[1])].at(wt)
    many = (count > 1).astype(float)
    for p in PAIRS:
        if edge in ("e3", "e5"):
            out[A[p]] = bulk[A[p]].at(1 - many) + tilde[p].at(many) + delta[p]
        else:
            out[A[p]] = bulk[A[p]] + delta[p]


def _one_normal(c, out, bulk, diss, A, C, w, n, strength):
    """One unit normal n per boundary point. The control D: the radius, strength 2 for the nn part (Hilditch et al. 2013). C4 (second round):
    the normalised sum of the normals of the faces a point lies on, so an edge acts as a chamfer; strength 1."""
    R, d = range(3), c.d
    key = lambda i, j: (min(i, j), max(i, j))
    Cn = sum((C[i].at(n[i]) for i in R), Form())
    X = {}
    for i, j in PAIRS:
        x = Form()
        for k in R:
            x = x - d(A[(i, j)], k).at(n[k]) + 0.5 * (d(A[key(k, j)], i) + d(A[key(k, i)], j)).at(n[k])
        X[(i, j)] = x - d("a", i, j) + diss[A[(i, j)]] - bulk[A[(i, j)]]
    q = lambda i, j: (1.0 if i == j else 0.0) - n[i] * n[j]
    for i, j in PAIRS:
        e = -0.5 * strength * Cn.at((2 * n[i] * n[j] - q(i, j)) * w)
        e = e - (C[j] - Cn.at(n[j])).at(n[i] * w) - (C[i] - Cn.at(n[i])).at(n[j] * w)
        for k in R:
            for l in R:
                p = q(i, k) * q(j, l) - 0.5 * q(i, j) * q(k, l)
                e = e + X[key(k, l)].at(p * w)
        out[A[(i, j)]] = bulk[A[(i, j)]] + e


def observers(c, rmax):
    """Matrices for (H, M_i, Theta, Z_i) and for curl A (6 components), at the points r <= rmax."""
    rhs, H, M, Z = equations(c)
    sel = np.where(c.r <= rmax)[0]
    cons = [q.rows(sel) for q in [H, *M, c.f("T"), *Z]]
    curl = []
    for i, j in PAIRS:
        e = Form()
        for a, b in ((i, j), (j, i)):
            k, l = (a + 1) % 3, (a + 2) % 3
            e = e + 0.5 * (c.d(sym("A", l, b), k) - c.d(sym("A", k, b), l))
        curl.append(e.rows(sel))
    return assemble(cons, NAMES, c.npts), assemble(curl, NAMES, c.npts), len(sel)


def free_wave(c, u0, t, reach=15.0):
    """The infinite-space solution of data in A alone (h = 0): every component of A is a wave with dA/dt = 0 at t = 0. By Fourier sums on a
    periodic box of half-width `reach` with the octant's spacing and points; nothing has come back to r <= 4 as long as t < 2 reach - 8."""
    n = int(np.ceil(reach / c.h))
    k = 2 * np.pi * np.fft.fftfreq(2 * n, c.h)
    kk = np.sqrt(k[:, None, None]**2 + k[None, :, None]**2 + np.fft.rfftfreq(2 * n, c.h)[None, None, :]**2 * 4 * np.pi**2)
    u = np.zeros((22, c.npts))
    for a, (i, j) in enumerate(PAIRS):
        if not np.any(u0.reshape(22, -1)[16 + a]):
            continue
        q = np.zeros((n, n, n))
        m = min(n, c.n)
        q[:m, :m, :m] = u0.reshape(22, c.n, c.n, c.n)[16 + a, :m, :m, :m]
        for ax in range(3):
            q = np.concatenate([np.flip(q, ax) * (-1 if (i == ax) != (j == ax) else 1), q], axis=ax)
        w = np.fft.irfftn(np.fft.rfftn(q) * np.cos(kk * t), s=q.shape)
        v = np.zeros((c.n,) * 3)
        v[:m, :m, :m] = w[n:n + m, n:n + m, n:n + m]
        u[16 + a] = v.ravel()
    return u.ravel()


def rms(m, u, npts):
    return np.sqrt(((m @ u)**2).sum() / npts)


def pulse(c):
    u = np.zeros((22, c.npts))
    u[0] = np.exp(-c.r**2 / 2)
    return u.ravel()


HERMITE = [lambda x: 1 + 0 * x, lambda x: -x, lambda x: x**2 - 1, lambda x: -x**3 + 3 * x, lambda x: x**4 - 6 * x**2 + 3]


def quadrupole(c, m=(1.0, 0.5, -1.5)):
    """Transverse trace-free data in A: the TT projection times the fourth power of the Laplacian's root, applied to diag(m) exp(-r^2/2);
    normalised to largest value 1. Everything else 0: the linearised constraints hold exactly."""
    g = np.exp(-c.r**2 / 2)

    def D(*axes):
        k = [axes.count(i) for i in range(3)]
        return HERMITE[k[0]](c.x[0]) * HERMITE[k[1]](c.x[1]) * HERMITE[k[2]](c.x[2]) * g

    R = range(3)
    lap2 = sum(D(i, i, j, j) for i in R for j in R)
    mdd = {(i, j): sum(m[k] * D(k, k, i, j) for k in R) for i, j in PAIRS}
    ldd = {(i, j): sum(D(k, k, i, j) for k in R) for i, j in PAIRS}
    lmdd = sum(m[k] * D(k, k, l, l) for k in R for l in R)
    u = np.zeros((22, c.npts))
    for a, (i, j) in enumerate(PAIRS):
        v = -(m[i] + m[j]) * ldd[(i, j)] + 0.5 * mdd[(i, j)]
        if i == j:
            v = v + m[i] * lap2 + 0.5 * lmdd
        u[16 + a] = v
    return (u / np.abs(u).max()).ravel()
