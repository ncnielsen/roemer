"""Exact solutions of the vacuum equations, with exact derivatives.

A quantity is carried with its first and second derivatives with respect to
(t, x, y, z) (`Jet`); products and functions follow the chain rule. Nothing
here uses a difference formula or a BSSN equation.

Sources: the Kerr-Schild form of the hole, BS 2.151 and 2.159 to 2.161; lapse,
shift and spatial metric of a spacetime metric, and the extrinsic curvature from
the time derivative of the metric, BS chapter 2; the definitions of the BSSN
fields, BS 11.33, 11.40, 11.46 and 11.47.
"""
import numpy as np

import equations as eq


class Jet:
    """`dd` is None when second derivatives are not wanted."""

    def __init__(self, v, d=None, dd=None):
        self.v, self.d, self.dd = v, d, dd

    def constant(self, c):
        z = np.zeros_like(self.v)
        return Jet(z + c, [z] * 4,
                   None if self.dd is None else [[z] * 4 for _ in range(4)])

    def second(self, f):
        """A symmetric table of second derivatives, if they are wanted."""
        if self.dd is None:
            return None
        m = [[None] * 4 for _ in range(4)]
        for a in range(4):
            for b in range(a, 4):
                m[a][b] = m[b][a] = f(a, b)
        return m

    def apply(self, f, f1, f2):
        """The function with value f and derivatives f1, f2 at self.v."""
        return Jet(f, [f1 * a for a in self.d], self.second(
            lambda a, b: f1 * self.dd[a][b] + f2 * self.d[a] * self.d[b]))

    def __add__(self, o):
        if not isinstance(o, Jet):
            return Jet(self.v + o, self.d, self.dd)
        return Jet(self.v + o.v, [a + b for a, b in zip(self.d, o.d)],
                   self.second(lambda a, b: self.dd[a][b] + o.dd[a][b]))
    __radd__ = __add__

    def __mul__(self, o):
        if not isinstance(o, Jet):
            return Jet(self.v * o, [a * o for a in self.d],
                       self.second(lambda a, b: self.dd[a][b] * o))
        return Jet(self.v * o.v,
                   [self.d[a] * o.v + self.v * o.d[a] for a in range(4)],
                   self.second(lambda a, b: self.dd[a][b] * o.v
                               + self.v * o.dd[a][b] + self.d[a] * o.d[b]
                               + self.d[b] * o.d[a]))
    __rmul__ = __mul__

    def __neg__(self): return self * -1.0
    def __sub__(self, o): return self + (-o)
    def __rsub__(self, o): return -self + o

    def __pow__(self, p):
        return self.apply(self.v ** p, p * self.v ** (p - 1),
                          p * (p - 1) * self.v ** (p - 2))

    def __truediv__(self, o):
        return self * (o ** -1.0 if isinstance(o, Jet) else 1.0 / o)

    def __rtruediv__(self, o): return (self ** -1.0) * o

    def log(self): return self.apply(np.log(self.v), 1 / self.v, -self.v ** -2.)
    def exp(self): return self.apply(*[np.exp(self.v)] * 3)
    def sin(self): return self.apply(np.sin(self.v), np.cos(self.v), -np.sin(self.v))
    def cos(self): return self.apply(np.cos(self.v), -np.sin(self.v), -np.cos(self.v))

    def diff(self, a):
        """The derivative along axis a; its own second one is unknown."""
        nan = np.full_like(self.v, np.nan)
        if self.dd is None:
            return Jet(self.d[a], [nan] * 4)
        return Jet(self.d[a], list(self.dd[a]), [[nan] * 4 for _ in range(4)])


def coordinates(t, x, y, z, second=True):
    out = []
    for a, v in enumerate(np.broadcast_arrays(t, x, y, z)):
        d = [np.zeros_like(v, float) for _ in range(4)]
        d[a] = d[a] + 1.0
        z = np.zeros_like(v, float)
        out.append(Jet(v, d, [[z] * 4 for _ in range(4)] if second else None))
    return out


def moving_kerr(X, mass=1.0, spin=0.7, velocity=0.3):
    """Kerr-Schild hole, spin along z, moving along x (a Lorentz boost)."""
    t, x, y, z = X
    w = (1.0 - velocity ** 2) ** -0.5
    x0 = w * (x - velocity * t)                 # coordinates at rest
    a = spin * mass
    b = x0 * x0 + y * y + z * z - a * a         # BS 2.161 solved for r^2
    r2 = 0.5 * (b + (b * b + 4.0 * a * a * z * z) ** 0.5)
    r = r2 ** 0.5
    H = mass * r2 * r / (r2 * r2 + a * a * z * z)
    l = [r.constant(1.0), (r * x0 + a * y) / (r2 + a * a),
         (r * y - a * x0) / (r2 + a * a), z / r]
    l = [w * l[0] - w * velocity * l[1], w * l[1] - w * velocity * l[0],
         l[2], l[3]]
    eta = [-1.0, 1.0, 1.0, 1.0]
    return [[2.0 * H * l[p] * l[q] + (eta[p] if p == q else 0.0)
             for q in range(4)] for p in range(4)]


def wavy(X, metric, size=0.05):
    """The same spacetime in coordinates x with X = x + size sin(k.x + c):
    the lapse, the shift and the metric then change in time everywhere."""
    k = np.array([[0.7, 0.5, -0.3, 0.4], [0.6, 0.4, 0.5, -0.3],
                  [-0.5, 0.3, 0.6, 0.5], [0.4, -0.6, 0.3, 0.5]])
    arg = [sum((k[p][a] * X[a] for a in range(4)), X[0].constant(0.3 * p))
           for p in range(4)]
    Y = [X[p] + size * arg[p].sin() for p in range(4)]
    # d Y^p / d x^a
    J = [[size * k[p][a] * arg[p].cos() + (1.0 if p == a else 0.0)
          for a in range(4)] for p in range(4)]
    g = metric(Y)
    return [[sum((g[p][q] * J[p][a] * J[q][b] for p in range(4)
                  for q in range(4)), X[0].constant(0.0)) for b in range(4)]
            for a in range(4)]


def flat(X):
    """Flat space; with `wavy` a gauge wave in all directions."""
    return [[X[0].constant((-1.0 if p == 0 else 1.0) if p == q else 0.0)
             for q in range(4)] for p in range(4)]


def bssn(g4, variable):
    """The 21 fields as jets. Second derivatives are known for the conformal
    factor, metric, lapse and shift, first ones for the others, in space and
    time."""
    g = [[g4[i + 1][j + 1] for j in range(3)] for i in range(3)]
    c = eq.inverse(g, False)
    det = g[0][0] * c[0][0] + g[0][1] * c[0][1] + g[0][2] * c[0][2]
    gu = [[c[i][j] / det for j in range(3)] for i in range(3)]
    low = [g4[0][i + 1] for i in range(3)]
    beta = [eq.total(gu[i][j] * low[j] for j in range(3)) for i in range(3)]
    alpha = (eq.total(beta[i] * low[i] for i in range(3)) - g4[0][0]) ** 0.5
    # d_t g_ij = -2 alpha K_ij + D_i beta_j + D_j beta_i, with
    # D_i beta_j + D_j beta_i = d_i beta_j + d_j beta_i - 2 Gamma^k_ij beta_k
    #   = beta^k d_k g_ij + g_kj d_i beta^k + g_ik d_j beta^k.
    K = [[(eq.total(beta[k] * g[i][j].diff(k + 1)
                    + g[k][j] * beta[k].diff(i + 1)
                    + g[i][k] * beta[k].diff(j + 1) for k in range(3))
           - g[i][j].diff(0)) / (2.0 * alpha) for j in range(3)]
         for i in range(3)]
    trK = eq.total(gu[i][j] * K[i][j] for i in range(3) for j in range(3))
    chi = det ** (-1.0 / 3.0)
    out = [None] * eq.NF
    out[eq.CONF] = chi if variable == "chi" else det.log() / 12.0
    cu = [[gu[i][j] / chi for j in range(3)] for i in range(3)]
    for i, j in eq.PAIRS:
        out[eq.METRIC[i][j]] = chi * g[i][j]
        out[eq.CURV[i][j]] = chi * (K[i][j] - g[i][j] * trK / 3.0)
    out[eq.TRK] = trK
    for i in range(3):
        out[eq.GAMMA[i]] = -eq.total(cu[i][j].diff(j + 1) for j in range(3))
        out[eq.BETA[i]] = beta[i]
    out[eq.ALPHA] = alpha
    return out


def solution(which, t, x, y, z, variable, second=True):
    metric = {"hole": moving_kerr, "gauge wave": flat}[which]
    return bssn(wavy(coordinates(t, x, y, z, second), metric), variable)


def given(jets):
    """The jets as fields with derivatives for equations.rates."""
    return eq.Given([j.v for j in jets], [j.d[1:] for j in jets],
                    [[r[1:] for r in j.dd[1:]] for j in jets])
