"""The model in the radius alone of ../../PEAKS.md, section 2: radial.py [H ...]
Full equations of check 5 (gauge source of the exact hole held fixed, damping gamma0), linear about the hole without spin, l = 0.
Fields: g_tt, g_ti = A n_i, g_ij = B d_ij + D n_i n_j, kept as the components tt, tx, xx, yy at the point (r, 0, 0), and their rates Q."""
import os, sys
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigs, ArpackNoConvergence
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
RIN, ROUT = 1.5, 32.


def weights(x, m):
    n = len(x); V = np.array([[xi ** k for xi in x] for k in range(n)], float); b = np.zeros(n); b[m] = [1, 1, 2][m]
    return np.linalg.solve(V, b)


def point(z, r, g0, H, dH):
    """rates of Q and C at points r; z = f, f', f'', q, q' of the four components, [20, n]"""
    f, f1, f2, q, q1 = z.reshape(5, 4, -1); n = len(r); ty = z.dtype
    sym = lambda v: (lambda g: (g.__setitem__((slice(None), 0, 0), v[0]), g.__setitem__((slice(None), 0, 1), v[1]), g.__setitem__((slice(None), 1, 0), v[1]), g.__setitem__((slice(None), 1, 1), v[2]), g.__setitem__((slice(None), 2, 2), v[3]), g.__setitem__((slice(None), 3, 3), v[3]), g)[-1])(np.zeros((n, 4, 4), ty))
    g = sym(f); gi = np.linalg.inv(g); d = np.zeros((n, 4, 4, 4), ty); d[:, 0] = sym(q); d[:, 1] = sym(f1)
    A, D, D1 = f[1], f[2] - f[3], f1[2] - f1[3]
    for k in (2, 3): d[:, k, 0, k] = d[:, k, k, 0] = A / r; d[:, k, 1, k] = d[:, k, k, 1] = D / r
    lap = np.array([2 * f1[0] / r, 2 * (f1[1] / r - A / r ** 2), 2 * (f1[2] / r - 2 * D / r ** 2), 2 * f1[3] / r + 2 * D / r ** 2])
    h = np.zeros((n, 4), ty); h[:, 0], h[:, 1] = H; dh = np.zeros((n, 4, 4), ty); dh[:, 1, 0], dh[:, 1, 1] = dH; dh[:, 2, 2] = dh[:, 3, 3] = H[1] / r
    G = .5 * (np.einsum('nbac->nabc', d) + np.einsum('ncab->nabc', d) - d); C = h + np.einsum('nbc,nabc->na', gi, G)
    Gu = np.einsum('ncd,ndab->ncab', gi, G); S = -(dh + dh.transpose(0, 2, 1)) + 2 * np.einsum('ncab,nc->nab', Gu, h)
    S += 2 * np.einsum('ncd,nef,neca,nfdb->nab', gi, gi, d, d, optimize=True) - 2 * np.einsum('ncd,nef,nace,nbdf->nab', gi, gi, G, G, optimize=True)
    N2 = -1 / gi[:, 0, 0]; al = np.sqrt(N2); tu = -gi[:, 0] * al[:, None]; td = np.zeros((n, 4), ty); td[:, 0] = -al
    S += g0[:, None, None] * (td[:, :, None] * C[:, None] + C[:, :, None] * td[:, None] - g * np.einsum('na,na->n', tu, C)[:, None, None])
    pr = 2 * gi[:, 0, 1] * q1 + gi[:, 1, 1] * f2 + gi[:, 2, 2] * lap
    return -N2 * (np.array([S[:, 0, 0], S[:, 0, 1], S[:, 1, 1], S[:, 2, 2]]) - pr), C


def hole(r): return np.array([-1 + 2 / r, 2 / r, 1 + 2 / r, 1 + 0 * r])


def source(r):
    f1 = np.array([-2 / r ** 2, -2 / r ** 2, -2 / r ** 2, 0 * r]); z = np.concatenate([hole(r), f1, 0 * f1, 0 * f1, 0 * f1]); o = 0 * r
    return -point(z, r, o, (o, o), (o, o))[1][:, :2].T


def near(L, x):
    """some eigenvalues near x; those that have not converged are left out"""
    try: return eigs(sp.csc_matrix(L, dtype=complex), 4, sigma=x, ncv=40, maxiter=20, return_eigenvectors=False)
    except ArpackNoConvergence as e: return e.eigenvalues


class Model:
    def __init__(s, h, edge, copied, gamma0, g2=.0013):
        n = int(round((ROUT - RIN) / h)) + 1; r = s.r = RIN + h * np.arange(n); s.n, s.h = n, h
        D1, D2, D6 = np.zeros((n, n)), np.zeros((n, n)), np.zeros((n, n))
        for i in range(n):
            a = min(max(i - 2, 0), n - 5); D1[i, a:a + 5] = weights(np.arange(a, a + 5) - i, 1) / h
            if 2 <= i < n - 2: D2[i, a:a + 5] = weights(np.arange(a, a + 5) - i, 2) / h ** 2
            else: a = min(max(i - 2, 0), n - 6); D2[i, a:a + 6] = weights(np.arange(a, a + 6) - i, 2) / h ** 2
            if 3 <= i < n - 3: D6[i, i - 3:i + 4] = [1, -6, 15, -20, 15, -6, 1]
        g0 = gamma0(r); H = source(r); dH = H @ D1.T; f = hole(r); z = np.concatenate([f, f @ D1.T, f @ D2.T, 0 * f, 0 * f])
        beta = 2 / (r + 2); N = 1 / np.sqrt(1 + 2 / r); s.c = 1 - 2 * beta
        drive, s.C0 = point(z, r, g0, H, dH); drive = drive + beta ** 2 / (12 * h * h) * (f @ D6.T)
        J = np.zeros((4, 20, n))
        for k in range(20):
            w = z.astype(complex); w[k] += 1e-30j; J[:, k] = point(w, r, g0, H, dH)[0].imag / 1e-30
        L = np.zeros((8, n, 8, n)); I = np.eye(n); ko = .1 / (64 * h) * D6; shift = (beta ** 2 / (12 * h * h))[:, None] * D6
        for a in range(4):
            L[a, :, 4 + a] += I; L[a, :, a] += ko; L[4 + a, :, 4 + a] += ko; L[4 + a, :, a] += shift
            for b in range(4):
                L[4 + a, :, b] += J[a, b][:, None] * I + J[a, 4 + b][:, None] * D1 + J[a, 8 + b][:, None] * D2
                L[4 + a, :, 4 + b] += J[a, 12 + b][:, None] * I + J[a, 16 + b][:, None] * D1
        S = np.zeros((8, n)); S[:4] = .1 / (64 * h) * (f @ D6.T); S[4:] = drive
        if edge == "held": L[:, n - 3:] = 0; S[:, n - 3:] = 0
        else:
            for a in range(4): L[4 + a, n - 1] = 0; L[4 + a, n - 1, 4 + a] = -s.c[-1] * D1[n - 1]; L[4 + a, n - 1, 4 + a, n - 1] -= N[-1] * g2
            S[:, n - 1] = 0
        if copied: L[:, :3] = L[:, 3:4]; S[:, :3] = S[:, 3:4]
        s.L, s.S = L.reshape(8 * n, 8 * n), S.reshape(-1)

    def modes(s, k=4):
        """the slowest modes; all of them for a small matrix, near the axis for a large one; the held points, which have rate zero, are left out"""
        keep = np.flatnonzero(np.abs(s.L).sum(1) > 0); L = s.L[np.ix_(keep, keep)]
        if len(keep) < 1500: w = np.linalg.eigvals(L)
        else: w = np.concatenate([near(L, x) for x in (.01, .003, .003 + .02j, .003 + .05j, .003 + .1j, .003 + .2j, .003 + .4j)])
        w = w[w.imag >= -1e-9]; w = w[np.argsort(-w.real)]; out = []
        for x in w:
            if all(abs(x - y) > 1e-7 for y in out): out.append(x)
        return np.array(out[:k])

    def run(s, u, drive, t_end, dt=2.):
        """the Runge-Kutta steps of the run itself, a quarter of h each; a state every dt"""
        L = sp.csr_matrix(s.L); k = int(np.ceil(dt / (.25 * s.h) - 1e-9)); q = dt / k; f = lambda v: L @ v + drive; out = [u]
        for _ in range(int(round(t_end / dt))):
            for _ in range(k): a = f(u); b = f(u + .5 * q * a); c = f(u + .5 * q * b); d = f(u + q * c); u = u + q / 6 * (a + 2 * b + 2 * c + d)
            out.append(u)
        return np.array(out).reshape(-1, 8, s.n)


def shells(m, U, dt=2.):
    e = (U[:, 0] ** 2 + 2 * U[:, 1] ** 2 + U[:, 2] ** 2 + 2 * U[:, 3] ** 2) * 4 * np.pi * m.r ** 2 * m.h; F = (1.5, 2.1, 4.2, 8.4, 16., 32.01)
    return {f"S{i}": (dt * np.arange(len(U)), np.sqrt(e[:, (m.r >= F[i] - 1e-9) & (m.r < F[i + 1])].sum(1))) for i in range(5)}


ONE, OWN = (lambda r: 1 + 0 * r), (lambda r: .001 + 3 * np.exp(-r ** 2 / 128))

if __name__ == "__main__":
    from maps import curve, peaks, repeated
    o = [np.abs(Model(h, "held", True, ONE).S.reshape(8, -1)[4:, int(round(1.5 / h)):-5]).max() for h in (.2, .1, .05)]; print(f"control 1: truncation error {o[0]:.2e}, {o[1]:.2e}, {o[2]:.2e}, orders {np.log2(o[0] / o[1]):.2f}, {np.log2(o[1] / o[2]):.2f}")
    for e in ("held", "incoming"):
        m = Model(.2, e, True, lambda r: 0 * r); b = np.exp(-((m.r - 20) / 2) ** 2) / m.r; u = np.zeros((8, m.n)); u[0] = b; u[4] = -m.c * np.gradient(b, m.h); U = m.run(u.reshape(-1), 0 * m.S, 40)
        k = (m.r > 10) & (m.r < 29); a = np.abs(U[:, 0] * m.r)[:, k].max(1); print(f"control 2, {e}: size at 0M {a[0]:.3f}, back at 24M to 30M {a[12:16].max():.3f}")
    for h in [float(x) for x in sys.argv[1:]] or [.2]:
        for gn, g in (("gamma0 = 1", ONE), ("its profile", OWN)):
            for e in ("held", "incoming"):
                for c in (True, False):
                    m = Model(h, e, c, g); w = m.modes(); print(f"\nh={h} {gn}, edge {e}, {'copied' if c else 'one-sided'}: slowest modes " + "; ".join(f"growth {x.real:+.5f}" + (f" (e in {1 / x.real:.0f}M)" if abs(x.real) > 1e-9 else "") + (f" period {2 * np.pi / x.imag:.0f}M" if x.imag > 1e-9 else " no swing") for x in w))
                    bump = np.zeros((8, m.n)); bump[0] = 1e-3 * np.exp(-((m.r - 10) / 2) ** 2)
                    for dn, u0, s in (("truncation", 0 * m.S, m.S), ("bump", bump.reshape(-1), 0 * m.S)):
                        if w[0].real > .05: print("   grows at once, not run"); break
                        Y = shells(m, m.run(u0, s, 1000)); out = []
                        for q in Y:
                            P = peaks(*curve(*Y[q])); ok, d = repeated(P); out.append(f"{q} {[int(p[2]) for p in P]}{' every %.0fM' % d.mean() if ok else ''}")
                        print(f"   {dn}: size at 100M, 1000M in S1 {Y['S1'][1][50]:.1e}, {Y['S1'][1][-1]:.1e}; tops " + "; ".join(out))
