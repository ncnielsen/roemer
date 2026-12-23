"""One flat boundary, no edges: the linearised system on a line 0 <= x <= L with the condition at x = L, tangential dependence
exp(i k_y y), and a mirror at x = 0. Growth rates (largest real part of the eigenvalues, times h) against k_y h show whether a condition fails on
a face already. Usage: face.py CONDITION ..."""
import sys
import numpy as np
from ops import Line
from cube import NAMES, PAIRS, parity, sym, MU, ETA, KO


def matrix(n, ky, bc, family="sbp", length=1.0, r=None, lam=1.0, tilt=(1.0, 0.0), ko=KO, narrow=False, tt="somm",
           gam="somm", lapse="somm", znormal=False):
    """r: radius for the 1/r terms (None: a plane wave condition). tilt = (n_x, n_y): the direction in which the conditions let waves out."""
    ln = Line(n, length, family)
    N, h = n, ln.h
    I = np.eye(N)
    px = lambda k: parity(k)[0]
    s1, s2 = 1j * np.sin(ky * h) * (4 - np.cos(ky * h)) / 3 / h, -(15 - 16 * np.cos(ky * h) + np.cos(2 * ky * h)) / 6 / h**2
    e = {k: np.zeros((N, 22 * N), complex) for k in NAMES}
    for a, k in enumerate(NAMES):
        e[k][:, a * N:(a + 1) * N] = I
    D1 = {p: ln.d1[p].toarray() for p in (1, -1)}
    D2 = {p: ln.d2[p].toarray() for p in (1, -1)}

    def d(k, *ax):
        v, p = e[k], px(k)
        if ax.count(2):
            return 0 * v
        if ax == (0, 0):
            return D2[p] @ v
        if ax == (1, 1):
            return s2 * v
        if 0 in ax:
            v = D1[p] @ v
        return s1 * v if 1 in ax else v

    R = range(3)
    lap = lambda k: d(k, 0, 0) + d(k, 1, 1)
    divb, divG = sum(d(f"b{i}", i) for i in R), sum(d(f"G{i}", i) for i in R)
    rhs = {"phi": 2 / 3 * (e["K"] + 2 * e["T"] - divb), "a": -2 * e["K"], "K": -lap("a"), "T": 0.5 * divG + lap("phi")}
    for i in R:
        rhs[f"b{i}"] = MU * e[f"G{i}"] - ETA * e[f"b{i}"]
        rhs[f"G{i}"] = lap(f"b{i}") + sum(d(f"b{j}", i, j) for j in R) / 3 - 4 / 3 * d("K", i) - 2 / 3 * d("T", i)
    tf = lambda q: {p: q[p] - (q[0, 0] + q[1, 1] + q[2, 2]) / 3 * (p[0] == p[1]) for p in PAIRS}
    hd = tf({(i, j): d(f"b{i}", j) + d(f"b{j}", i) for i, j in PAIRS})
    ad = tf({(i, j): -d("a", i, j) - 0.5 * lap(sym("h", i, j)) + 0.5 * (d(f"G{i}", j) + d(f"G{j}", i)) + 0.5 * d("phi", i, j) for i, j in PAIRS})
    for p in PAIRS:
        rhs[sym("h", *p)] = -2 * e[sym("A", *p)] + hd[p]
        rhs[sym("A", *p)] = ad[p]
    Z = [0.5 * (e[f"G{i}"] - sum(d(sym("h", i, j), j) for j in R)) for i in R]
    M = [sum(d(sym("A", i, j), j) for j in R) - 2 / 3 * (d("K", i) + 2 * d("T", i)) for i in R]
    kt = -(2 * np.sin(ky * h / 2))**6 / (64 * h)
    for k in NAMES:
        rhs[k] = rhs[k] + ko * ((ln.ko[px(k)].toarray() + kt * I) @ e[k])
    nx, ny = tilt
    ri = 0.0 if r is None else 1 / r
    out = lambda v, p: nx * D1[p] @ v + ny * s1 * v + ri * v
    b = N - 1
    if bc != "none":
        full = dict(rhs)
        for k, v in [("K", np.sqrt(2)), ("T", 1.0)] + [(f"G{i}", 1.0) for i in R]:
            rhs[k] = full[k].copy()
            rhs[k][b] = (-v * out(e[k], px(k)))[b]
        if lapse == "bjorhus":      # bulk minus the condition: keeps the tangential Laplacian of a (Hilditch et al. 2013, Eq. 17)
            rhs["K"][b] += -d("a", 1, 1)[b] * (nx == 1)
        if gam == "bjorhus":        # every wave in Gamma-beta at its own speed, sources and tangential terms kept
            for i, c in zip(R, (1.0, np.sqrt(MU), np.sqrt(MU))):
                p = px(f"b{i}")
                sec = (4 / 3 if i == 0 else 1.0) * D2[p] @ e[f"b{i}"]
                rhs[f"G{i}"][b] = (full[f"G{i}"] - sec - c * D1[px(f"G{i}")] @ e[f"G{i}"])[b]
        S = {p: -out(e[sym("A", *p)], px(sym("A", *p))) for p in PAIRS}
        A = lambda *p: sym("A", *p)
        if bc == "B":
            for p in PAIRS:
                rhs[A(*p)] = rhs[A(*p)].copy()
                rhs[A(*p)][b] = S[p][b]
        else:
            dZ = [out(Z[i], -1 if i == 0 else 1) for i in R]
            if narrow:                    # the derivative of Z with the bulk's second derivatives of h
                dZ = [ri * Z[i] + sum(q * 0.5 * (d(f"G{i}", a) - sum(d(sym("h", i, j), a, j) for j in R)) for a, q in ((0, nx), (1, ny))) for i in R]
            if znormal:                   # Z leaves along the face's normal, the other fields along tilt
                dZ = [ri * Z[i] + 0.5 * (d(f"G{i}", 0) - sum(d(sym("h", i, j), 0, j) for j in R)) for i in R]
            C = [(M[i] + d("T", i) + dZ[i]) / (1.0 if znormal else nx) * lam for i in R]
            dA = {p: 0 * S[p] for p in PAIRS}
            dA[0, 0] = -C[0]; dA[0, 1] = -C[1]; dA[0, 2] = -C[2]
            q = {p: S[p] - full[A(*p)] for p in ((1, 1), (2, 2), (1, 2))}
            if tt == "psi0":
                q = {(i, j): -d(A(i, j), 0) + 0.5 * (d(A(0, j), i) + d(A(0, i), j)) - d("a", i, j) - full[A(i, j)] for i, j in q}
            half = 0.5 * (q[1, 1] - q[2, 2])
            dA[1, 1] = 0.5 * C[0] + half; dA[2, 2] = 0.5 * C[0] - half; dA[1, 2] = q[1, 2]
            for p in PAIRS:
                rhs[A(*p)] = full[A(*p)].copy()
                rhs[A(*p)][b] += dA[p][b]
    return np.vstack([rhs[k] for k in NAMES]), ln


def growth(n, kh, bc, cut=0.05, **kw):
    """Largest real part in units of 1/h. Eigenvalues |w| < cut/h are left out: the system has zero modes in Jordan blocks (a constant
    a with growing h), which round-off spreads over a small circle."""
    m, ln = matrix(n, kh, bc, length=n - 0.5, **kw)
    w = np.linalg.eigvals(m)
    return w[np.abs(w) > cut].real.max()


KH = (0.0, 0.1, 0.3, 0.6, 1.0, 1.5, 2.0, 2.5)

if __name__ == "__main__":
    print("largest growth rate times h, at k_y h =", KH)
    for bc in sys.argv[1:]:
        for fam in ("sbp", "biased"):
            for narrow in (False, True) if bc[0] == "C" else (False,):
                for tilt in ((1.0, 0.0), (0.8, 0.6), (0.6, 0.8)):
                    g = [growth(16, k, bc, family=fam, tilt=tilt, narrow=narrow) for k in KH]
                    print(f"{bc:3s} {fam:6s} {'narrow' if narrow else 'nested'} n={tilt} " + " ".join(f"{v:8.4f}" for v in g), flush=True)
