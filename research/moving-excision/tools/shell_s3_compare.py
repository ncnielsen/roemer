"""The slow part of the metric error (late minus early) on two grids, from the dumps: python3 tools/shell_s3_compare.py <dir> n:t0:t1 n:t0:t1
As axisymmetric profiles on the same radii and angles (Legendre fit per layer, cubic in radius): size, and how alike the shapes are (1: same shape and sign)."""
import sys
import numpy as np

PAIRS = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
R = np.linspace(1.3, 2.5, 25)
C = np.polynomial.legendre.leggauss(12)[0]

def profile(n, t):
    d = np.fromfile(f"{sys.argv[1]}/dump_n{n}_t{t}.bin").reshape(-1, 14)
    x, e = d[:, :3], d[:, 4:]
    r, rho = np.linalg.norm(x, axis=1), np.hypot(x[:, 0], x[:, 1])
    g, L = np.zeros((len(d), 4, 4)), np.zeros((len(d), 4, 4))
    for k, (i, j) in enumerate(PAIRS):
        g[:, i, j] = g[:, j, i] = e[:, k]
    L[:, 0, 0] = L[:, 3, 3] = 1
    L[:, 1, 1], L[:, 1, 2], L[:, 2, 1], L[:, 2, 2] = x[:, 0] / rho, x[:, 1] / rho, -x[:, 1] / rho, x[:, 0] / rho
    c = np.einsum("nai,nij,nbj->nab", L, g, L)
    ct, ir = x[:, 2] / r, np.rint((r - 1.3) * int(n)).astype(int)
    out = np.zeros((ir.max() + 1, 10, len(C)))
    for i in range(ir.max() + 1):
        m = ir == i
        s, S = np.sqrt(1 - ct[m] ** 2), np.sqrt(1 - C ** 2)
        V, W = np.polynomial.legendre.legvander(ct[m], 8), np.polynomial.legendre.legvander(C, 8)
        for k, (a, b) in enumerate(PAIRS):
            o = ((a in (1, 2)) + (b in (1, 2))) % 2
            q = np.linalg.lstsq(V * s[:, None] if o else V, c[m, PAIRS[k][0], PAIRS[k][1]], rcond=None)[0]
            out[i, k] = (W @ q) * (S if o else 1)
    rr = 1.3 + np.arange(ir.max() + 1) / int(n)
    # local cubic interpolation in radius
    res = np.zeros((len(R), 10, len(C)))
    for j, v in enumerate(R):
        b = min(max(int((v - 1.3) * int(n)) - 1, 0), len(rr) - 4)
        w = [np.prod([(v - rr[b + l]) / (rr[b + k] - rr[b + l]) for l in range(4) if l != k]) for k in range(4)]
        res[j] = sum(w[k] * out[b + k] for k in range(4))
    return res

p = {}
for a in sys.argv[2:]:
    n, t0, t1 = a.split(":")
    p[n] = (profile(n, t0), profile(n, t1))
(a, b) = p
for name, lo, hi in (("whole shell", 0, 3), ("R < 1.7M", 0, 1.7), ("R > 1.9M", 1.9, 3)):
    m = (R >= lo) & (R <= hi)
    size = lambda u: np.sqrt((u[m] ** 2).sum(1).mean())
    like = lambda u, v: (u[m] * v[m]).sum() / np.sqrt((u[m] ** 2).sum() * (v[m] ** 2).sum())
    for what, f in (("early error", lambda q: q[0]), ("late error", lambda q: q[1]), ("slow part", lambda q: q[1] - q[0])):
        u, v = f(p[a]), f(p[b])
        print(f"{name:11s} {what:11s}: M/{a} {size(u):.2e}, M/{b} {size(v):.2e}, order {np.log(size(u) / size(v)) / np.log(int(b) / int(a)):5.2f}, likeness {like(u, v):+.3f}")
