import sys
sys.path.insert(0, "<SCRATCH>/areas/spacetime/py"); sys.path.insert(0, "<SCRATCH>/areas/spacetime/check")
import numpy as np
from compare import run_probe, GROUP
rng = np.random.default_rng(7)
def symm(n, m):  # second derivatives symmetric in the pair
    a = rng.uniform(-1, 1, (3, 3, m)); a = 0.5 * (a + a.transpose(1, 0, 2)); return a.reshape(9 * m)
def state():
    """a generic point: det gt != 1, tr At != 0, Theta != 0, Gamma-hat unrelated to the metric"""
    M = np.eye(3) + 0.25 * rng.uniform(-1, 1, (3, 3)); g = M @ M.T
    six = [g[0, 0], g[0, 1], g[0, 2], g[1, 1], g[1, 2], g[2, 2]]
    u = [rng.uniform(0.2, 1.1)] + six + list(rng.uniform(-1, 1, 1 + 6 + 1 + 3)) + [rng.uniform(0.3, 1.5)] + list(rng.uniform(-0.5, 0.5, 3))
    v = list(u) + list(rng.uniform(-1, 1, 3)) + list(symm(9, 1)) + list(rng.uniform(-1, 1, 18)) + list(symm(9, 6)) + list(rng.uniform(-1, 1, 3 + 3 + 9 + 3)) + list(symm(9, 1)) + list(rng.uniform(-1, 1, 9)) + list(symm(9, 3))
    v += list(rng.uniform(-1, 1, 22)) + list(rng.uniform(-0.1, 0.1, 11))
    return v
N = 4000
pts = [state() for _ in range(N)]
def heads(form): 
    return [f"{form} {l} {s} 2 0.75 {k1} {k2} {div} evolved" for l, s in (("1+log", "gamma"), ("harmonic", "harmonic")) for k1, k2, div in ((0, 0, 0), (0.7, 0, 0), (0.7, -0.5, 0), (0.7, 0.4, 1))]
def many(form):
    hs = heads(form)
    return run_probe([hs[i % len(hs)] + " " + " ".join("%.17e" % x for x in p) for i, p in enumerate(pts)], tag="_id")
a, b, c, d = many("ccz4"), many("z4cc"), many("z4c"), many("sc10")
def report(name, x, y):
    print(name, " ".join("%s %.1e" % (g, (np.abs(x - y)[:, list(ix)].max(1) / np.maximum(np.abs(x)[:, list(ix)].max(1), 1.0)).max()) for g, ix in GROUP.items()))
report("ccz4 - z4cc (4000 generic points)", a, b)
print("points where all 22 numbers are equal to the last bit:", int((a == b).all(1).sum()), "of", N)
report("ccz4 - z4c  (same points)        ", a, c)
report("(1,0) system - z4c               ", d, c)
