"""One mini boson star, at rest or moving, as start data: the metric, its curvature, lapse, shift and the field at given points.
Written for this plan from the equations of a static star in polar-areal coordinates and the boost of arXiv:2108.11995, Sec. 2.3 and 2.4. Its writer had read other codes' star routines before (../../CLEAN_ROOM.md) and copied none of them.
    python3 -I star.py            solves the star, prints its numbers and tests the moving star against Einstein's equations
Action as in Roemer: R/16 pi - (|d phi|^2 + |phi|^2)/2, mass of the boson 1, phi = A(r) exp(i omega t)."""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline


class Star:
    def __init__(self, amplitude, outer=60.0, step=0.004):
        self.amplitude = amplitude

        def rhs(r, y, w2):
            a, m, p, q, s, n = y                       # ln lapse, mass, field, its slope, ln(isotropic/areal radius), boson number
            x2 = 1 / (1 - 2 * m / r); la = np.exp(-2 * a); f2, v = p * p, p * p
            kin = w2 * f2 * la
            da = (x2 - 1) / (2 * r) + 2 * np.pi * r * (x2 * kin + q * q - x2 * v)
            dx = (1 - x2) / (2 * r) + 2 * np.pi * r * (x2 * kin + q * q + x2 * v)
            return [da, 2 * np.pi * r * r * (kin + q * q / x2 + v), q, -(2 / r + da - dx) * q + x2 * (1 - w2 * la) * p, (np.sqrt(x2) - 1) / r,
                    4 * np.pi * r * r * np.sqrt(x2 * w2 * la) * f2]

        r0 = 1e-3

        def shoot(w2, end, dense=False):
            rho = w2 * amplitude**2 + amplitude**2; c = (1 - w2) * amplitude / 6
            y = [0.0, 2 * np.pi * rho * r0**3 / 3, amplitude + c * r0**2, 2 * c * r0, 0.0, 0.0]
            node = lambda r, y, w: y[2]; up = lambda r, y, w: y[3] - 1e-14
            node.terminal = up.terminal = True; up.direction = 1
            return solve_ivp(rhs, (r0, end), y, "DOP853", args=(w2,), rtol=1e-12, atol=1e-16, events=None if dense else (node, up), dense_output=dense)

        lo, hi = 1.0, 3.0                              # omega^2 with lapse 1 at the centre: too large gives a node
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if mid in (lo, hi): break
            s = shoot(mid, outer)
            if len(s.t_events[0]): hi = mid
            else: lo = mid
        ends = [shoot(w, outer).t[-1] for w in (lo, hi)]
        cut = min(ends) - 9.0                          # there the two solutions still agree to about 1e-7 of the field
        s = shoot(lo, cut, dense=True); r = np.linspace(r0, cut, int(cut / step)); y = s.sol(r)
        a, m, p, q, li, n = y; M = m[-1]
        x2 = 1 / (1 - 2 * M / cut); shift = 0.5 * np.log(1 - 2 * M / cut) - a[-1]      # Schwarzschild outside: lapse^2 = 1 - 2M/r
        iso_out = 0.5 * (np.sqrt(cut * cut - 2 * M * cut) + cut - M)                   # its isotropic radius
        li = li + np.log(iso_out / cut) - li[-1]; R = r * np.exp(li)
        self.omega = np.sqrt(lo) * np.exp(shift); self.mass, self.number, self.edge = M, n[-1], R[-1]
        self.fall = -q[-1] / p[-1] * (cut / R[-1]) / np.sqrt(x2)
        full = lambda u: np.concatenate([u[:0:-1], u])                                 # even in r
        Rf = np.concatenate([-R[::-1], R]); two = lambda u: np.concatenate([u[::-1], u])
        self.ln_lapse = CubicSpline(Rf, two(a + shift)); self.ln_psi2 = CubicSpline(Rf, two(-li)); self.field = CubicSpline(Rf, two(p))

    def profile(self, R):
        """lapse, psi^2, A and their slopes over the isotropic radius R"""
        R = np.asarray(R, float); o = R > self.edge; i = np.minimum(R, self.edge); q = self.mass / (2 * np.maximum(R, 1e-30))
        al = np.exp(self.ln_lapse(i)); dal = al * self.ln_lapse(i, 1); p2 = np.exp(self.ln_psi2(i)); dp2 = p2 * self.ln_psi2(i, 1); A = self.field(i); dA = self.field(i, 1)
        Rs = np.maximum(R, 1e-30); tail = self.field(self.edge) * np.exp(-self.fall * (Rs - self.edge)) * self.edge / Rs
        return (np.where(o, (1 - q) / (1 + q), al), np.where(o, (1 + q) ** 2, p2), np.where(o, tail, A),
                np.where(o, 2 * q / Rs / (1 + q) ** 2, dal), np.where(o, -2 * q / Rs * (1 + q), dp2), np.where(o, -tail * (self.fall + 1 / Rs), dA))


def moving(star, X, velocity, centre, t=0.0):
    """g, K, lapse, shift (upper index), phi (complex) and Pi = (d_t phi - shift.grad phi)/lapse at the points X (3, ...) and time t."""
    v = np.asarray(velocity, float); v2 = v @ v; G = 1 / np.sqrt(1 - v2); shape = X.shape[1:]
    L = np.eye(4); L[0, 0] = G; L[0, 1:] = L[1:, 0] = -G * v
    if v2 > 0: L[1:, 1:] += (G - 1) * np.outer(v, v) / v2
    x = (X.reshape(3, -1).T - np.asarray(centre, float)).T; y = L @ np.concatenate([np.full((1, x.shape[1]), t), x])      # the star's own coordinates
    R = np.sqrt((y[1:] ** 2).sum(0)); Rs = np.maximum(R, 1e-12); n = y[1:] / Rs
    al, p2, A, dal, dp2, dA = star.profile(R); p4, dp4 = p2**2, 2 * p2 * dp2
    grad = np.einsum("i...,ia->a...", n, L[1:])                                        # dR/dx^a in the grid's coordinates
    S = np.einsum("ia,ib->ab", L[1:], L[1:]); T = np.outer(L[0], L[0])
    g4 = -al**2 * T[..., None] + p4 * S[..., None]
    dg = (-2 * al * dal * T[..., None] + dp4 * S[..., None])[None] * grad[:, None, None]  # d_c g_ab
    g = g4[1:, 1:]; gi = np.moveaxis(np.linalg.inv(np.moveaxis(g, -1, 0)), 0, -1); low = g4[0, 1:]
    beta = np.einsum("ij...,j...->i...", gi, low); lapse = np.sqrt((beta * low).sum(0) - g4[0, 0])
    d = dg[1:, 1:, 1:]; C = 0.5 * (np.einsum("ikj...->kij...", d) + np.einsum("jki...->kij...", d) - d)      # C_kij
    K = (dg[1:, 0, 1:] + np.einsum("ji...->ij...", dg[1:, 0, 1:]) - 2 * np.einsum("kij...,k...->ij...", C, beta) - dg[0, 1:, 1:]) / (2 * lapse)
    ph = np.exp(1j * star.omega * y[0]); phi = A * ph; dphi = dA * ph * grad + 1j * star.omega * phi * L[0][:, None]
    Pi = (dphi[0] - (beta * dphi[1:]).sum(0)) / lapse
    f = lambda a: a.reshape(a.shape[:-1] + shape)
    return f(g), f(K), f(lapse), f(beta), f(phi), f(Pi)


def constraints(star, velocity, h, points=40, seed=1):
    """Largest residue of the Hamiltonian and momentum constraints at random points, by 4th-order differences of step h."""
    rng = np.random.default_rng(seed); X0 = rng.uniform(-8, 8, (3, points)); e = np.eye(3); cen = np.zeros(3)
    F = lambda dx: moving(star, X0 + np.asarray(dx, float)[:, None], velocity, cen)
    D = lambda k, i: (8 * (F(h * e[i])[k] - F(-h * e[i])[k]) - (F(2 * h * e[i])[k] - F(-2 * h * e[i])[k])) / (12 * h)
    inv = lambda g: np.moveaxis(np.linalg.inv(np.moveaxis(g, -1, 0)), 0, -1); E = lambda s, *a: np.einsum(s, *a)
    w = {1: 8, -1: -8, 2: -1, -2: 1}

    def gamma(dx):
        Y = np.asarray(dx, float); d = np.array([sum(c * F(Y + s * h * e[i])[0] for s, c in w.items()) / (12 * h) for i in range(3)])
        return 0.5 * E("kl...,lij...->kij...", inv(F(Y)[0]), E("ilj...->lij...", d) + E("jli...->lij...", d) - d)

    g, K, al, be, phi, Pi = F(np.zeros(3)); gi = inv(g); U = gamma(np.zeros(3)); dU = np.array([sum(c * gamma(s * h * e[i]) for s, c in w.items()) / (12 * h) for i in range(3)])
    Ric = E("kkij...->ij...", dU) - E("jkik...->ij...", dU) + E("kkl...,lij...->ij...", U, U) - E("kjl...,lik...->ij...", U, U)
    tr = E("ij...,ij...->...", gi, K); Ku = E("ik...,jl...,kl...->ij...", gi, gi, K); dphi = np.array([D(4, i) for i in range(3)]); gg = E("ij...,i...,j...->...", gi, dphi.conj(), dphi).real
    rho = 0.5 * (abs(Pi) ** 2 + gg + abs(phi) ** 2); ham = E("ij...,ij...->...", gi, Ric) + tr**2 - (Ku * K).sum((0, 1)) - 16 * np.pi * rho
    dK = np.array([D(1, i) for i in range(3)]); dg = np.array([D(0, i) for i in range(3)])
    cov = dK - E("lki...,lj...->kij...", U, K) - E("lkj...,il...->kij...", U, K); mom = E("jk...,kij...->i...", gi, cov) - E("jk...,ijk...->i...", gi, cov)
    S = -(Pi.conj() * dphi).real                                                        # momentum density -n^a T_ai
    return abs(ham).max(), abs(mom - 8 * np.pi * S).max(), abs(16 * np.pi * rho).max(), abs(8 * np.pi * S).max()


if __name__ == "__main__":
    s = Star(0.05); print(f"mass {s.mass:.6f}  boson number {s.number:.6f}  frequency {s.omega:.6f}  (Roemer: 0.610, 0.627267, 0.895)")
    ok = abs(s.number / 0.627267 - 1) < 1e-5 and abs(s.omega - 0.895) < 6e-4
    for h in (0.4, 0.2):
        c = constraints(s, (0.08, 0.06, 0.0), h); print(f"moving star, differences of step {h}: Hamiltonian {c[0]:.2e} of {c[2]:.2e}, momentum {c[1]:.2e} of {c[3]:.2e}"); last = c
    ok &= last[0] < 1e-3 * last[2] and last[1] < 1e-3 * last[3]
    print("passed" if ok else "FAILED"); sys.exit(0 if ok else 1)
