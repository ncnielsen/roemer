"""One-dimensional difference operators on N points x_i = (i + 1/2) h of the half line, i = 0 .. N-1, with a symmetry at x = 0 and the
outer boundary at the last point, x = L, h = L / (N - 1/2). Built on the full line (2N points) and folded with the parity +1 or -1."""
import numpy as np
import scipy.sparse as sp

SBP_H = [17 / 48, 59 / 48, 43 / 48, 49 / 48]
SBP_D1 = [[-24 / 17, 59 / 34, -4 / 17, -3 / 34],
          [-1 / 2, 0, 1 / 2],
          [4 / 43, -59 / 86, 0, 59 / 86, -4 / 43],
          [3 / 98, 0, -59 / 98, 0, 32 / 49, -4 / 49]]
SBP_D2 = [[2, -5, 4, -1],
          [1, -2, 1],
          [-4 / 43, 59 / 43, -110 / 43, 59 / 43, -4 / 43],
          [-1 / 49, 0, 59 / 49, -118 / 49, 64 / 49, -4 / 49]]
BIASED_D1 = [[-25 / 12, 4, -3, 4 / 3, -1 / 4], [-1 / 4, -5 / 6, 3 / 2, -1 / 2, 1 / 12]]
BIASED_D2 = [[45 / 12, -154 / 12, 214 / 12, -156 / 12, 61 / 12, -10 / 12],
             [10 / 12, -15 / 12, -4 / 12, 14 / 12, -6 / 12, 1 / 12]]
C1 = [1 / 12, -8 / 12, 0, 8 / 12, -1 / 12]
C2 = [-1 / 12, 16 / 12, -30 / 12, 16 / 12, -1 / 12]


def _banded(n, centre, closure, sign):
    a = sp.lil_matrix((n, n))
    for i in range(len(closure), n - len(closure)):
        for k, c in enumerate(centre):
            if c:
                a[i, i + k - 2] = c
    for i, row in enumerate(closure):
        for j, c in enumerate(row):
            if c:
                a[i, j] = c
                a[n - 1 - i, n - 1 - j] = sign * c
    return a.tocsr()


class Line:
    def __init__(self, n, length, family="sbp"):
        """family: "sbp" (order 4 inside, 2 in four boundary points) or "biased" (order 4 everywhere, the solver's)."""
        self.n, self.h = n, length / (n - 0.5)
        self.x = (np.arange(n) + 0.5) * self.h
        m, h = 2 * n, self.h
        c1, c2 = (SBP_D1, SBP_D2) if family == "sbp" else (BIASED_D1, BIASED_D2)
        d1 = _banded(m, C1, c1, -1) / h
        d2 = _banded(m, C2, c2, 1) / h**2
        # Kreiss-Oliger: -1/(64 h) W^-1 D3' D3, W the diagonal norm; inside, the solver's sixth difference
        d3 = sp.diags([-1.0, 3.0, -3.0, 1.0], [0, 1, 2, 3], shape=(m - 3, m)).tocsr()
        w = np.ones(m)
        if family == "sbp":
            w[:4], w[-4:] = SBP_H, SBP_H[::-1]
        ko = -sp.diags(1 / w) @ (d3.T @ d3) / (64 * h)
        # the solver's dissipation: only where three points exist on both sides
        d6 = sp.diags([1.0, -6.0, 15.0, -20.0, 15.0, -6.0, 1.0], range(-3, 4), shape=(m, m)).tolil()
        d6[:3], d6[-3:] = 0, 0
        ko0 = d6.tocsr() / (64 * h)
        flip = sp.csr_matrix(np.fliplr(np.eye(n)))
        self.I = sp.identity(n, format="csr")
        self.d1, self.d2, self.ko, self.ko0 = {}, {}, {}, {}
        for p in (1, -1):
            e = sp.vstack([p * flip, self.I]).tocsr()
            for name, full in (("d1", d1), ("d2", d2), ("ko", ko), ("ko0", ko0)):
                f = (full.tocsr()[n:] @ e).tocsr()
                f.eliminate_zeros()
                getattr(self, name)[p] = f
