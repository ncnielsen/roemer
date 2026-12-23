"""One edge: a square of n x n points, 0 <= x, y <= L with mirrors at x = 0 and y = 0 and the condition at x = L and y = L; dependence
exp(i k_z z). Eigenvalues of the whole system. Usage: edge.py N BC:EDGE[:FAMILY] ..."""
import sys
import numpy as np
import scipy.sparse as sp
import cube as q
from ops import Line


class Column(q.Cube):
    def __init__(self, n, length, family, kz):
        self.n, self.ln = n, Line(n, length, family)
        self.h, self.npts, self.cache = self.ln.h, n * n, {}
        x, h, t = self.ln.x, self.ln.h, kz * self.ln.h
        self.x = [v.ravel() for v in np.meshgrid(x, x, indexing="ij")] + [np.zeros(n * n)]
        self.r = np.sqrt(self.x[0]**2 + self.x[1]**2)
        self.nr = [v / self.r for v in self.x]
        self.face = [v > x[-1] - 0.5 * h for v in self.x[:2]] + [np.zeros(n * n, bool)]
        self.z = dict(d1=1j * np.sin(t) * (4 - np.cos(t)) / 3 / h, d2=-(15 - 16 * np.cos(t) + np.cos(2 * t)) / 6 / h**2,
                      ko=-(2 * np.sin(t / 2))**6 / (64 * h))

    def op(self, kind, axes, par):
        key = (kind, tuple(sorted(axes)), tuple(par))
        if key not in self.cache:
            l, m = self.ln, [self.ln.I, self.ln.I, 1.0]
            if len(axes) == 2 and axes[0] == axes[1]:
                m[axes[0]] = l.d2[par[axes[0]]] if axes[0] < 2 else self.z["d2"]
            else:
                for i in axes:
                    m[i] = getattr(l, kind)[par[i]] if i < 2 else self.z[kind]
            self.cache[key] = (m[2] * sp.kron(m[0], m[1])).tocsr()
        return self.cache[key]


def growth(n, bc, edge, family, kh, cut=0.05):
    g = Column(n, n - 0.5, family, kh)
    m, _ = q.build(n, n - 0.5, bc, family, edge, grid=g)
    w = np.linalg.eigvals(m.toarray())
    return w[np.abs(w) > cut].real.max(), np.abs(w).max()


if __name__ == "__main__":
    n = int(sys.argv[1])
    print("largest growth rate times h at k_z h = 0, 0.5, 1.3; then the largest |eigenvalue| times h (RK4 with dt = h/4 needs about < 11)")
    for spec in sys.argv[2:]:
        bc, edge, fam = (spec + ":sbp").split(":")[:3]
        g = [growth(n, bc, edge, fam, k) for k in (0.0, 0.5, 1.3)]
        print(f"{spec:14s} " + " ".join(f"{a:8.4f}" for a, _ in g) + "   " + f"{max(b for _, b in g):6.2f}", flush=True)
