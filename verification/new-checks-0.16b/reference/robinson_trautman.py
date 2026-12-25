"""Does the Robinson-Trautman metric of Moxon et al. 2021 (arXiv:2110.08635, Eqs. 53, 54) solve Einstein's equations in empty space, and with which rate of change of omega?
Their Eq. 55 is taken with an unknown factor k in front. Prints the Ricci tensor at one point for an axisymmetric omega, as a polynomial in k: it vanishes for k = 1/12 only.
Needs sympy; about half a minute."""
import sympy as sp

u, r, th, ph, k = sp.symbols("u r theta phi k")
w = sp.Function("w")(u, th)


def laplace(f):
    return sp.diff(f, th, 2) + sp.cos(th) / sp.sin(th) * sp.diff(f, th)


def eth2(f):                                            # both eth^2 and ethbar^2 of a real function without phi
    return sp.diff(f, th, 2) - sp.cos(th) / sp.sin(th) * sp.diff(f, th)


W = (w + laplace(w) - 1) / r - 2 / (r**2 * w**2)
U = sp.diff(w, th) / r
x = [u, r, th, ph]
g = sp.zeros(4)
g[0, 0] = -((r * W + 1) * w - r**2 * U**2)
g[0, 1] = g[1, 0] = -w
g[0, 2] = g[2, 0] = -(r**2) * U
g[2, 2] = r**2
g[3, 3] = r**2 * sp.sin(th) ** 2
up = g.inv().applyfunc(sp.simplify)
G = [[[sum(up[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d])) for d in range(4)) / 2 for c in range(4)] for b in range(4)] for a in range(4)]


def ricci(b, c):
    return sum(sp.diff(G[a][b][c], x[a]) - sp.diff(G[a][b][a], x[c]) + sum(G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a] for d in range(4)) for a in range(4))


rate = -k * (w**4 * laplace(laplace(w) + 2 * w) - w**3 * eth2(w) ** 2)      # eth^2 ethbar^2 f = lap(lap + 2) f
omega = 1 + sp.cos(th) ** 3 / 5 + sp.cos(th) ** 2 / 7
for b, c in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2), (3, 3)]:
    R = ricci(b, c).doit()
    R = R.subs(sp.diff(w, u, 2), sp.diff(rate, u)).doit().subs(sp.diff(w, u), rate).doit().subs(w, omega).doit()
    R = sp.N(sp.expand(R.subs({r: sp.Rational(7, 2), th: sp.Rational(9, 10)})), 12)
    root = f"  -> k = {sp.solve(R, k)[0]}" if abs(R.coeff(k, 1)) > 1e-6 else ""
    print(f"R_{b}{c} = {R}{root}")
