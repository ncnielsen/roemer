"""Controls K1 and K2 of PLAN.md, and the two forms of the equations against each other. Run: python3 test_equations.py"""
import numpy as np
from equations import *

r = np.array([1.5, 1.8, 2.0, 2.7, 5.0, 11.0, 32.0, 48.0])
rng = np.random.default_rng(1)
for rho in (0.0, 2.0):
    hole = Hole(r, g0=lambda r: 0.3 + 1 / r, g2=lambda r: 0.7 + 0.2 / r, rho=rho)
    u, du = hole.first()
    v, dv, ddv = hole.second()
    Ca, F, C2, C3, C4 = constraints_first(hole, u, du)
    worst = max(np.abs(x).max() for x in (rhs_first(hole, u, du), rhs_second(hole, v, dv, ddv), constraint_second(hole, v, dv), Ca, F, C2, C3, C4))
    print(f"K1 rho={rho}: largest rate or constraint of the exact hole {worst:.1e} (allowed 1e-11)", "met" if worst < 1e-11 else "MISSED")

# K2. L06: F_a = t^c d_c C_a and C_ia = d_i C_a up to combinations of C_a and C_iab. Linear in the perturbation: the rows of the
# difference, as functions of (du, du'), must lie in the span of the rows of C_a and C_iab. C_ia as printed has d_j Phi_ik where d_i C_a has d_i Phi_jk,
# so C_ijab, the curl of C_iab, is allowed there too; the plan did not say so. Both remainders are printed.
flat3 = lambda C3: np.stack([C3[:, 0, 0, 0], C3[:, 0, 0, 1], C3[:, 0, 1, 1], C3[:, 0, 2, 2], C3[:, 1, 0, 2], C3[:, 1, 1, 2]], 1)
hole = Hole(r, g0=lambda r: 0.3 + 0 * r, g2=lambda r: 0.7 + 0 * r)
u, du = hole.first()


def all_rows(r):
    """Jacobians at the radii r of the rates, C_a, C_iab, F_a, C_ra."""
    h = Hole(r, g0=lambda r: 0.3 + 0 * r, g2=lambda r: 0.7 + 0 * r)
    a, b = h.first()
    f = lambda k: linearise(lambda x, y: (lambda c: [c[0][:, :2], flat3(c[3]), c[1][:, :2], c[2][:, 0, :2], c[4][:, 0].reshape(len(r), -1)][k])(constraints_first(h, x, y)), a, b)
    return linearise(lambda x, y: rhs_first(h, x, y), a, b), f(0), f(1), f(2), f(3), f(4), Split(sym(a[:, :4]))


(J, K), (A, _), (c3a, c3b), (Fa, Fb), (Ra, Rb), (c4a, c4b), sp = all_rows(r)
d = 1e-3
w = {-2: 1 / 12, -1: -2 / 3, 1: 2 / 3, 2: -1 / 12}
dJ, dK, dA = [sum(w[k] * all_rows(r + k * d)[i][j] for k in w) / d for i, j in ((0, 0), (0, 1), (1, 0))]
worst = 0.0
for n in range(len(r)):
    # variables (x, x', x'') of the perturbation at one radius; C = A x; C' = A' x + A x'; dC/dt = A (J x + K x')
    Z = np.zeros_like(A[n])
    C = np.hstack([A[n], Z]); dC = np.hstack([dA[n], A[n]])
    tC = np.hstack([A[n] @ J[n], A[n] @ K[n]])
    F_ = np.hstack([Fa[n], Fb[n]]); R_ = np.hstack([Ra[n], Rb[n]])
    base = np.vstack([C, np.hstack([c3a[n], c3b[n]])])
    for name, left in (("C_ra", R_ - dC), ("F_a", F_ - (tC - sp.shift[n, 0] * dC) / sp.N[n])):
        strict, rest = [np.abs(left.T - b.T @ np.linalg.lstsq(b.T, left.T, rcond=None)[0]).max() for b in (base, np.vstack([base, np.hstack([c4a[n], c4b[n]])]))]
        worst = max(worst, rest)
        print(f"   r={r[n]:5.1f} {name:5s} size {np.abs(left).max():.1e}  not explained by C_a, C_iab: {strict:.1e}; with C_ijab: {rest:.1e}")
print(f"K2 remainder {worst:.1e} (allowed 1e-9)", "met" if worst < 1e-9 else "MISSED")

# The two forms: with Phi = d psi, the second time derivative of psi is the same.
q = u[:, :4] + 1e-2 * rng.standard_normal((len(r), 4)); dq = du[:, :4] + 1e-2 * rng.standard_normal((len(r), 4))
ddq = rng.standard_normal((len(r), 4)); Q = 1e-2 * rng.standard_normal((len(r), 4)); dQ = rng.standard_normal((len(r), 4))
second = rhs_second(hole, np.hstack([q, Q]), np.hstack([dq, dQ]), ddq)[:, 4:]


def pi_of(q, dq, Q):
    s = Split(sym(q))
    return (s.shift[:, :1] * dq - Q) / s.N[:, None]


h = 1e-40
Pi, dPi = pi_of(q, dq, Q), np.imag(pi_of(q + 1j * h * dq, dq + 1j * h * ddq, Q + 1j * h * dQ)) / h
phi = grad(q, dq, r)
dphi = np.hstack([ddq, (dq[:, 1] / r - q[:, 1] / r**2)[:, None], ((dq[:, 2] - dq[:, 3]) / r - (q[:, 2] - q[:, 3]) / r**2)[:, None]])
t = rhs_first(hole, np.hstack([q, Pi, phi]), np.hstack([dq, dPi, dphi]))
# d_t of Q = -N Pi + N^r Phi_r, by the chain rule along the rates
tq = t[:, :4]
Qf = lambda q, Pi, p: (lambda s: -s.N[:, None] * Pi + s.shift[:, :1] * p)(Split(sym(q)))
first = np.imag(Qf(q + 1j * h * tq, Pi + 1j * h * t[:, 4:8], dq + 1j * h * t[:, 8:12])) / h
print(f"forms: d_t psi - Q {np.abs(tq - Q).max():.1e}, d_t d_t psi, largest difference {np.abs(first - second).max():.1e} of {np.abs(second).max():.1e}")
