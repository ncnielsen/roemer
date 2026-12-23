"""Linear forms: an expression that is linear in the evolved fields, kept as one sparse matrix per field; and RK4."""
import numpy as np
import scipy.sparse as sp


class Form:
    def __init__(self, terms=None):
        self.t = dict(terms or {})

    def __add__(self, o):
        t = dict(self.t)
        for k, m in o.t.items():
            t[k] = t[k] + m if k in t else m
        return Form(t)

    def __neg__(self):
        return -1.0 * self

    def __sub__(self, o):
        return self + (-1.0) * o

    def __rmul__(self, c):
        return Form({k: c * m for k, m in self.t.items()})

    def left(self, op):
        """op applied to the expression."""
        return Form({k: (op @ m).tocsr() for k, m in self.t.items()})

    def at(self, w):
        """The expression times the pointwise weight w; rows where w = 0 disappear."""
        out = {}
        for k, m in self.t.items():
            r = (sp.diags(w) @ m).tocsr()
            r.eliminate_zeros()
            out[k] = r
        return Form(out)

    def rows(self, sel):
        return Form({k: m.tocsr()[sel] for k, m in self.t.items()})


def assemble(forms, names, n):
    rows = forms[0].t
    nr = next(iter(rows.values())).shape[0]
    m = sp.bmat([[f.t.get(k, sp.csr_matrix((nr, n))) for k in names] for f in forms], format="csr")
    m.eliminate_zeros()
    return m


def rk4(m, u, dt, steps, every=1, look=None):
    """Classical Runge-Kutta for u' = m u; look(t, u) every `every` steps, stops if it returns True."""
    if look:
        look(0.0, u)
    for s in range(1, steps + 1):
        k1 = m @ u
        k2 = m @ (u + 0.5 * dt * k1)
        k3 = m @ (u + 0.5 * dt * k2)
        k4 = m @ (u + dt * k3)
        u = u + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if look and s % every == 0 and look(s * dt, u):
            break
    return u
