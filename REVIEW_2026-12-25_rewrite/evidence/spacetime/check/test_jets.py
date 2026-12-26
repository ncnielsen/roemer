import sys; sys.path.insert(0, "<SCRATCH>/areas/spacetime/py"); sys.path.insert(0, "<SCRATCH>/areas/spacetime/check")
import numpy as np
from jets import *
s = Space(4); rng = np.random.default_rng(1)
f = rand_poly(s, rng, 2.0, 0.3); g = rand_poly(s, rng, 1.0, 0.3)
# compare the derivatives of f**(-1/3)*g with finite differences of the polynomials
def ev(j, x): return sum(c * x[0]**m[0] * x[1]**m[1] * x[2]**m[2] for c, m in zip(j.v, s.idx))
h = f.pow(-1/3) * g / (f + g)
F = lambda x: ev(f, x) ** (-1/3) * ev(g, x) / (ev(f, x) + ev(g, x))
e = 1e-3
def d(fn, x, k):
    r = 0
    for o, w in [(-2, 1/12), (-1, -8/12), (1, 8/12), (2, -1/12)]:
        y = list(x); y[k] += o * e; r += w * fn(y)
    return r / e
print(h.x - F([0,0,0]), h.D(0).x - d(F, [0,0,0], 0), h.D(1).D(2).x - d(lambda y: d(F, y, 1), [0,0,0], 2))
