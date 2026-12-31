"""Criterion 10 of PLAN.md: the metric of section 7 by computer algebra (sympy). Prints what is left of every quantity that must be 0."""
import sympy as sp

M, r, v = sp.symbols("M r v", positive=True)
x, y, z = sp.symbols("x y z", real=True)
X = [None, x, y, z]  # the hole's own coordinates; nothing depends on its time
R, n = r + M, [x / r, y / r, z / r]
s = 2 * M / R


def left(e):
    """e with r^2 = x^2 + y^2 + z^2 put in, as a fraction in lowest terms."""
    e = sp.together(sp.sympify(e))
    top, _ = sp.fraction(e)
    return sp.factor(sp.rem(sp.expand(top), x**2 + y**2 + z**2 - r**2, x))


def d(e, c):
    """The derivative along coordinate c, with dr/dx^i = x^i/r."""
    return sp.Integer(0) if c == 0 else sp.diff(e, X[c]) + X[c] / r * sp.diff(e, r)


delta = lambda i, j: 1 if i == j else 0
g, dens = sp.zeros(4, 4), sp.zeros(4, 4)
g[0, 0] = -(1 - s)
dens[0, 0] = -((R / r) ** 2) * (1 + s) * (1 + s**2)
for i in range(3):
    g[0, i + 1] = g[i + 1, 0] = s**2 * n[i]
    dens[0, i + 1] = dens[i + 1, 0] = 4 * M**2 * n[i] / r**2
    for j in range(3):
        g[i + 1, j + 1] = (R / r) ** 2 * (delta(i, j) - n[i] * n[j]) + (1 + s) * (1 + s**2) * n[i] * n[j]
        dens[i + 1, j + 1] = delta(i, j) - M**2 * n[i] * n[j] / r**2

root = (R / r) ** 2  # sqrt(-det g)
print("g (densitised inverse) / sqrt(-det g) - 1:", [left(e) for e in g * dens / root - sp.eye(4)])
print("-det g - (R/r)^4:", left(-g.det(method="berkowitz") - root**2))
print("box x^a, at rest:", [left(sum(d(dens[a, b], a) for a in range(4))) for b in range(4)])

# A boost along x: x' = L x_lab, det L = 1. The lab's densitised inverse metric is L^-1 dens L^-T, and d/dx_lab^a = L^c_a d/dx'^c.
c = 1 / sp.sqrt(1 - v**2)
L = sp.Matrix([[c, -c * v, 0, 0], [-c * v, c, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
Li = L.subs(v, -v)
print("L L^-1 - 1:", list((L * Li - sp.eye(4)).applyfunc(sp.simplify)))
moving = Li * dens * Li.T
print("box x^a, moving:", [left(sp.simplify(sum(L[e, a] * d(moving[a, b], e) for a in range(4) for e in range(4)))) for b in range(4)])

# The Ricci tensor of the same metric in (t, r, theta, phi)
t, th, ph = sp.symbols("t theta phi", positive=True)
S = [t, r, th, ph]
G = sp.Matrix([[-(1 - s), s**2, 0, 0], [s**2, (1 + s) * (1 + s**2), 0, 0], [0, 0, R**2, 0], [0, 0, 0, R**2 * sp.sin(th) ** 2]])
I = G.inv().applyfunc(sp.simplify)
C = [[[sp.simplify(sum(I[a, e] * (sp.diff(G[e, b], S[q]) + sp.diff(G[e, q], S[b]) - sp.diff(G[b, q], S[e])) for e in range(4)) / 2) for q in range(4)] for b in range(4)] for a in range(4)]
ricci = lambda b, q: sum(sp.diff(C[a][b][q], S[a]) - sp.diff(C[a][b][a], S[q]) + sum(C[a][a][e] * C[e][b][q] - C[a][q][e] * C[e][b][a] for e in range(4)) for a in range(4))
print("Ricci tensor:", [sp.simplify(ricci(b, q)) for b in range(4) for q in range(b, 4)])
print("at r = M: g_tt =", G[0, 0].subs(r, M), ", area =", 4 * sp.pi * G[2, 2].subs(r, M))
