"""Truncated Taylor polynomials ("jets") in three variables about a point: exact derivatives by algebra."""
import numpy as np, itertools, math

class Space:
    def __init__(self, N):
        self.N = N
        self.idx = [m for m in itertools.product(range(N + 1), repeat=3) if sum(m) <= N]
        self.pos = {m: i for i, m in enumerate(self.idx)}
        self.n = len(self.idx)
        a, b, c = [], [], []
        for i, m in enumerate(self.idx):
            for j, q in enumerate(self.idx):
                s = (m[0] + q[0], m[1] + q[1], m[2] + q[2])
                if sum(s) <= N:
                    a.append(i); b.append(j); c.append(self.pos[s])
        self.a, self.b, self.c = np.array(a), np.array(b), np.array(c)
        # derivative maps
        self.d = []
        for k in range(3):
            src, dst, w = [], [], []
            for i, m in enumerate(self.idx):
                if m[k] > 0:
                    q = list(m); q[k] -= 1
                    src.append(i); dst.append(self.pos[tuple(q)]); w.append(m[k])
            self.d.append((np.array(src), np.array(dst), np.array(w, dtype=float)))

class Jet:
    __slots__ = ("s", "v")
    def __init__(self, s, v):
        self.s, self.v = s, v
    @staticmethod
    def const(s, x):
        v = np.zeros(s.n); v[0] = x
        return Jet(s, v)
    def _c(self, o):
        return o if isinstance(o, Jet) else Jet.const(self.s, float(o))
    def __add__(self, o): return Jet(self.s, self.v + self._c(o).v)
    __radd__ = __add__
    def __neg__(self): return Jet(self.s, -self.v)
    def __sub__(self, o): return Jet(self.s, self.v - self._c(o).v)
    def __rsub__(self, o): return Jet(self.s, self._c(o).v - self.v)
    def __mul__(self, o):
        if not isinstance(o, Jet): return Jet(self.s, self.v * o)
        s = self.s
        return Jet(s, np.bincount(s.c, weights=self.v[s.a] * o.v[s.b], minlength=s.n))
    __rmul__ = __mul__
    def __truediv__(self, o):
        if not isinstance(o, Jet): return Jet(self.s, self.v / o)
        return self * o.pow(-1.0)
    def __rtruediv__(self, o): return self._c(o) * self.pow(-1.0)
    def pow(self, p):
        """x**p by the Taylor series about the constant part."""
        x0 = self.v[0]
        d = Jet(self.s, self.v.copy()); d.v[0] = 0.0
        d = d * (1.0 / x0)
        out = Jet.const(self.s, 1.0); term = Jet.const(self.s, 1.0); c = 1.0
        for k in range(1, self.s.N + 1):
            c = c * (p - k + 1) / k
            term = term * d
            out = out + term * c
        return out * (x0 ** p)
    def D(self, k):
        src, dst, w = self.s.d[k]
        v = np.zeros(self.s.n); v[dst] = self.v[src] * w
        return Jet(self.s, v)
    @property
    def x(self): return float(self.v[0])

def rand_poly(s, rng, c0, amp):
    v = amp * (2 * rng.random(s.n) - 1.0)
    # falling with the degree so that everything stays of order one
    for i, m in enumerate(s.idx):
        v[i] /= math.factorial(m[0]) * math.factorial(m[1]) * math.factorial(m[2])
    v[0] = c0 + v[0]
    return Jet(s, v)
