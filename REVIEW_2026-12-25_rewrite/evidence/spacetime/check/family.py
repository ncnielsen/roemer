"""Is CCZ4 = Z4c + a few terms? Both taken from the code (probe1) at generic points, the extra terms written here from the physical equations."""
import sys
sys.path.insert(0, "<SCRATCH>/areas/spacetime/py"); sys.path.insert(0, "<SCRATCH>/areas/spacetime/check")
import numpy as np
src = open("<SCRATCH>/areas/spacetime/check/identity.py").read()
exec(compile(src[:src.index("a, b, c, d = many")], "identity.py", "exec"))
ccz4, z4c, bssn = many("ccz4"), many("z4c"), many("bssn")
S6 = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
def full(v):
    m = np.zeros((3, 3))
    for x, (i, j) in zip(v, S6): m[i, j] = m[j, i] = x
    return m
damp = [(0, 0, 0), (0.7, 0, 0), (0.7, -0.5, 0), (0.7, 0.4, 1)]
out = z4c.copy()
nob = z4c.copy()   # BSSN from Z4c: no Theta, no damping, metric's Gamma in the undifferentiated Ricci term
for q, p in enumerate(pts):
    p = np.array(p); u = p[:22]; o = 22
    dchi = p[o:o + 3]; o += 3 + 9
    dgt = np.array([full(p[o + 6 * k:o + 6 * k + 6]) for k in range(3)]); o += 18 + 54
    o += 3; dth = p[o:o + 3]; o += 3; o += 9
    dal = p[o:o + 3]; o += 3 + 9
    dbeta = p[o:o + 9].reshape(3, 3); o += 9        # dbeta[j][i] = d_j beta^i
    k1, k2, div = damp[(q % 8) % 4]
    chi, g, Kh, At, T, G, al = u[0], full(u[1:7]), u[7], full(u[8:14]), u[14], u[15:18], u[18]
    gi = np.linalg.inv(g); K = Kh + 2 * T
    low = 0.5 * (np.einsum("ijk->kij", dgt) + np.einsum("jik->kij", dgt) - dgt)   # Gt_kij
    Gd = np.einsum("il,jk,ljk->i", gi, gi, low)
    Z = 0.5 * (G - Gd); Zl = g @ Z; divb = np.trace(dbeta)
    ak1 = k1 if div else al * k1
    # the five extra terms of the covariant system
    out[q, 7] += 2 * chi * Z @ dal
    out[q, 14] += -al * T * K - 0.5 * al * Z @ dchi - chi * Z @ dal
    X = np.outer(Zl, dchi) + np.outer(dchi, Zl); X = al * (X - g * (2 * Z @ dchi) / 3) - 2 * al * T * At
    out[q, 8:14] += [X[i, j] for i, j in S6]
    out[q, 15:18] += -2 * T * gi @ dal - 4 / 3 * al * K * Z + 2 * (2 / 3 * Z * divb - Z @ dbeta) + 2 * ak1 * Z
def rep(name, x, y): print(name, " ".join("%s %.1e" % (g, (np.abs(x - y)[:, list(ix)].max(1) / np.maximum(np.abs(x)[:, list(ix)].max(1), 1.0)).max()) for g, ix in GROUP.items()))
rep("ccz4 - z4c                ", ccz4, z4c)
rep("ccz4 - (z4c + extra terms)", ccz4, out)
