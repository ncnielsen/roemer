"""No boundary at all: the largest growth rate of a plane wave exp(i k.x) in the 22 linear equations with uniform constraint damping kappa_1,
exact derivatives. A stability problem that shows here is not the outer condition's.
Two rows per kappa_1: all fields free, and with the traces of h and A removed after every step (as the solver does)."""
import numpy as np
import scipy.sparse as sp
import cube as q
from forms import assemble


class Point(q.Cube):
    def __init__(self, k):
        self.npts, self.k = 1, k

    def op(self, kind, axes, par):
        return sp.csr_matrix([[np.prod([1j * self.k[i] for i in axes])]])


def matrix(k, kappa):
    c = Point(k)
    rhs, H, M, Z = q.equations(c)
    rhs["K"] = rhs["K"] + kappa * c.f("T")
    rhs["T"] = rhs["T"] - 2 * kappa * c.f("T")
    for i in range(3):
        rhs[f"G{i}"] = rhs[f"G{i}"] - 4 * kappa * Z[i]
    return assemble([rhs[n] for n in q.NAMES], q.NAMES, 1).toarray()


P = np.eye(22)
for s in (10, 16):
    t = [s, s + 3, s + 5]
    P[np.ix_(t, t)] -= 1 / 3

if __name__ == "__main__":
    ks = (0.1, 0.3, 1.0, 3.0, 10.0)
    dirs = [np.array(v) / np.linalg.norm(v) for v in ((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 2, 3))]
    print("largest real part of the eigenvalues over four directions, at |k| =", ks)
    for kappa in (0.0, 0.1, 0.5, 3.0):
        for name, p in (("free", np.eye(22)), ("trace-free", P)):
            g = [max(np.linalg.eigvals(p @ matrix(k * d, kappa) @ p).real.max() for d in dirs) for k in ks]
            print(f"kappa_1 = {kappa:3.1f} {name:10s} " + " ".join(f"{v:9.5f}" for v in g))
