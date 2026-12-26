"""Truncated Taylor polynomials ("jets") in three variables about a point: exact derivatives by algebra, 50 digits."""
import itertools
import math
import mpmath as mp


class Space:
    def __init__(self, order):
        self.order = order
        self.idx = [m for m in itertools.product(range(order + 1), repeat=3) if sum(m) <= order]
        self.pos = {m: i for i, m in enumerate(self.idx)}
        self.n = len(self.idx)
        self.pairs = [[] for _ in self.idx]  # the products that make each coefficient
        for i, m in enumerate(self.idx):
            for j, q in enumerate(self.idx):
                s = tuple(a + b for a, b in zip(m, q))
                if sum(s) <= order:
                    self.pairs[self.pos[s]].append((i, j))
        self.d = []
        for k in range(3):
            row = []
            for m in self.idx:
                up = tuple(a + (b == k) for b, a in enumerate(m))
                row.append((self.pos[up], up[k]) if up in self.pos else None)
            self.d.append(row)


class Jet:
    __slots__ = ("s", "v")

    def __init__(self, s, v):
        self.s, self.v = s, v

    @staticmethod
    def const(s, x):
        v = [mp.mpf(0)] * s.n
        v[0] = mp.mpf(x)
        return Jet(s, v)

    def _c(self, o):
        return o if isinstance(o, Jet) else Jet.const(self.s, o)

    def __add__(self, o):
        return Jet(self.s, [a + b for a, b in zip(self.v, self._c(o).v)])

    __radd__ = __add__

    def __neg__(self):
        return Jet(self.s, [-a for a in self.v])

    def __sub__(self, o):
        return Jet(self.s, [a - b for a, b in zip(self.v, self._c(o).v)])

    def __rsub__(self, o):
        return self._c(o) - self

    def __mul__(self, o):
        if not isinstance(o, Jet):
            return Jet(self.s, [a * o for a in self.v])
        a, b = self.v, o.v
        return Jet(self.s, [mp.fsum(a[i] * b[j] for i, j in p) for p in self.s.pairs])

    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, Jet):
            return Jet(self.s, [a / o for a in self.v])
        return self * o.pow(-1)

    def __rtruediv__(self, o):
        return self._c(o) * self.pow(-1)

    def pow(self, p):
        """x**p by the Taylor series about the constant part."""
        x0 = self.v[0]
        d = Jet(self.s, [mp.mpf(0)] + [a / x0 for a in self.v[1:]])
        out = Jet.const(self.s, 1)
        term = Jet.const(self.s, 1)
        c = mp.mpf(1)
        for k in range(1, self.s.order + 1):
            c = c * (p - k + 1) / k
            term = term * d
            out = out + term * c
        return out * (x0**p)

    def D(self, k):
        """d/dx_k; the highest order is lost."""
        return Jet(self.s, [mp.mpf(0) if e is None else self.v[e[0]] * e[1] for e in self.s.d[k]])

    @property
    def x(self):
        return self.v[0]


def random_polynomial(s, rng, c0, amp):
    """c0 plus a polynomial with random Taylor coefficients of order amp."""
    v = [mp.mpf(rng.uniform(-amp, amp)) / math.prod(math.factorial(q) for q in m) for m in s.idx]
    v[0] += mp.mpf(c0)
    return Jet(s, v)
