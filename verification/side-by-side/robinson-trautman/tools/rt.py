"""The Robinson-Trautman wave of check 10 (../PLAN.md, section 3), independent of both codes: numpy and scipy only.

The metric is that of Moxon et al. 2021 (arXiv:2110.08635, Eqs. 53, 54), its scalar w(u, theta, phi) obeys
    dw/du = -(w^4 D4 w - w^3 |eth^2 w|^2) / 12,   D4 = lap (lap + 2)
(the factor 1/12: ../../../new-checks-0.16b/reference/robinson_trautman.py). In coordinates that are inertial at infinity the retarded time is
F = int w du, the strain is ethbar^2 F and the news ethbar^2 w / w, both at fixed F."""
import numpy as np
from scipy.interpolate import make_interp_spline

START = [(1, 0, 0.3), (2, 0, 0.8), (2, 1, 0.3 + 0.2j), (2, 2, 0.6 - 0.3j), (3, 1, 0.1 + 0.1j), (3, 3, 0.15)]      # times A; m < 0 by reality
RADIUS, L_SCALAR = 15.0, 16


def legendre(l_max, theta):
    """Normalised P_lm (Condon-Shortley sign) with first and second derivative in theta: arrays [l][m] of values at theta."""
    s, c = np.sin(theta), np.cos(theta)
    p = {(0, 0): np.full_like(theta, np.sqrt(0.25 / np.pi))}
    for m in range(l_max + 1):
        if m:
            p[m, m] = -np.sqrt((2 * m + 1) / (2 * m)) * s * p[m - 1, m - 1]
        if m < l_max:
            p[m + 1, m] = np.sqrt(2 * m + 3) * c * p[m, m]
        for l in range(m + 2, l_max + 1):
            a, b = np.sqrt((4 * l * l - 1) / (l * l - m * m)), np.sqrt(((l - 1) ** 2 - m * m) / (4 * (l - 1) ** 2 - 1))
            p[l, m] = a * (c * p[l - 1, m] - b * p[l - 2, m])
    d = {(l, m): l * c / s * v - (np.sqrt((l * l - m * m) * (2 * l + 1) / (2 * l - 1)) / s * p[l - 1, m] if l > m else 0) for (l, m), v in p.items()}
    dd = {(l, m): -c / s * d[l, m] + (m * m / s**2 - l * (l + 1)) * v for (l, m), v in p.items()}
    return p, d, dd


class Sphere:
    """Gauss-Legendre rings times even points in phi; analysis is exact for products up to l_grid."""

    def __init__(self, l_grid):
        x, w = np.polynomial.legendre.leggauss(l_grid + 1)
        n_phi = 2 * l_grid + 2
        phi = 2 * np.pi * np.arange(n_phi) / n_phi
        self.theta, self.phi = (a.ravel() for a in np.meshgrid(np.arccos(x), phi, indexing="ij"))
        self.weight = np.repeat(w * 2 * np.pi / n_phi, n_phi)

    def scalar(self, l_max):
        """Y_lm, m = -l..l in the order of both codes: matrix (points, modes)."""
        p, _, _ = legendre(l_max, self.theta)
        return np.stack([(p[l, abs(m)] * ((-1) ** m if m < 0 else 1)) * np.exp(1j * m * self.phi) for l in range(l_max + 1) for m in range(-l, l + 1)], 1)

    def modes(self, f, l_max):
        """Modes l <= l_max of real fields f (fields, points), ring by ring: (fields, modes), the numbers f @ conj(scalar) * weight."""
        n_phi = np.count_nonzero(self.theta == self.theta[0])
        p, _, _ = legendre(l_max, self.theta[::n_phi])
        F = np.fft.rfft(f.reshape(len(f), -1, n_phi), axis=2) * self.weight[::n_phi, None]
        out = np.empty((len(f), (l_max + 1) ** 2), complex)
        for m in range(l_max + 1):
            a = F[:, :, m] @ np.stack([p[l, m] for l in range(m, l_max + 1)], 1)
            i = np.array([l * l + l for l in range(m, l_max + 1)])
            out[:, i - m] = (-1) ** m * a.conj()
            out[:, i + m] = a
        return out

    def spin_minus_2(self, l_max):
        """The harmonics of spin -2 as ethbar^2 Y / sqrt((l+2)!/(l-2)!), l >= 2: matrix (points, modes)."""
        p, d, dd = legendre(l_max, self.theta)
        s, c = np.sin(self.theta), np.cos(self.theta)
        out = []
        for l in range(2, l_max + 1):
            n = np.sqrt((l - 1) * l * (l + 1) * (l + 2))
            for m in range(-l, l + 1):
                k = l, abs(m)
                f = (-1) ** m if m < 0 else 1
                # ethbar^2 = (d_th - i/s d_ph - c/s)(d_th - i/s d_ph) on a scalar, with d_ph = i m
                v = dd[k] - c / s * d[k] + m * m / s**2 * p[k] + 2 * m * (d[k] / s - c / s**2 * p[k])
                out.append(f * v / n * np.exp(1j * m * self.phi))
        return np.stack(out, 1)


class Wave:
    """The solution from retarded time u0 to u1 for the size A."""

    def __init__(self, A, u0, u1, dt=4e-4, keep=5, l_grid=26):
        self.A, self.sphere = A, Sphere(l_grid)
        L = L_SCALAR
        p, d, dd = legendre(L, self.sphere.theta)
        s, c, ph = np.sin(self.sphere.theta), np.cos(self.sphere.theta), self.sphere.phi
        cols = []
        for l in range(L + 1):
            for m in range(-l, l + 1):        # real harmonics: cos for m >= 0, sin for m < 0
                k, a = (l, abs(m)), abs(m)
                f = 1.0 if m == 0 else np.sqrt(2.0)
                t, dt_ = (np.cos(a * ph), -a * np.sin(a * ph)) if m >= 0 else (np.sin(a * ph), a * np.cos(a * ph))
                re = dd[k] * t - c / s * d[k] * t + a * a / s**2 * p[k] * t
                im = 2 * (d[k] / s - c / s**2 * p[k]) * dt_
                cols.append((f * p[k] * t, f * d[k] * t, f * p[k] / s * dt_, f * re, f * im, l))
        self.Y, self.Yt, self.Yp, self.S_re, self.S_im = (np.stack([q[i] for q in cols], 1) for i in range(5))
        l = np.array([q[5] for q in cols], float)
        self.lap, self.D4 = -l * (l + 1), (l - 1) * l * (l + 1) * (l + 2)
        self.fast(l_grid)
        a = np.zeros(len(l))
        a[0] = np.sqrt(4 * np.pi)
        for ll, m, v in START:
            i = ll * ll + ll
            if m == 0:
                a[i] = A * v
            else:                             # 2 Re(v Y_lm) = sqrt(2) (Re v cos - Im v sin) P
                a[i + m], a[i - m] = np.sqrt(2) * A * np.real(v), -np.sqrt(2) * A * np.imag(v)
        rows, integ, total = [a.copy()], [np.zeros_like(a)], np.zeros_like(a)
        steps = int(np.ceil((u1 - u0) / dt / keep)) * keep
        for n in range(1, steps + 1):
            k1 = self.rate(a)
            b = a + dt / 2 * k1
            k2 = self.rate(b)
            c_ = a + dt / 2 * k2
            k3 = self.rate(c_)
            e = a + dt * k3
            total = total + dt / 6 * (a + 2 * b + 2 * c_ + e)
            a = a + dt / 6 * (k1 + 2 * k2 + 2 * k3 + self.rate(e))
            if n % keep == 0:
                rows.append(a)
                integ.append(total)
        self.u = u0 + dt * keep * np.arange(len(rows))
        self.coefficients = make_interp_spline(self.u, np.array(rows), k=7)
        self.integral = make_interp_spline(self.u, np.array(integ), k=7)

    def fast(self, l_grid):
        """The same matrices as a product of rings and points in phi, for `rate` (some thirty times faster than Y @ a)."""
        L, rings, n_phi = L_SCALAR, l_grid + 1, 2 * l_grid + 2
        ms = np.arange(-L, L + 1)
        self.index = np.array([[l * l + l + m if l >= abs(m) else -1 for l in range(L + 1)] for m in ms])
        ph = self.sphere.phi[:n_phi]
        self.t0 = np.stack([np.cos(m * ph) if m >= 0 else np.sin(-m * ph) for m in ms])
        self.t1 = np.stack([-m * np.sin(m * ph) if m >= 0 else -m * np.cos(m * ph) for m in ms])
        th = self.sphere.theta[::n_phi]
        p, d, dd = legendre(L, th)
        s, c = np.sin(th), np.cos(th)
        self.P, self.Q, self.X = (np.zeros((2 * L + 1, rings, L + 1)) for _ in range(3))
        for i, m in enumerate(ms):
            for l in range(abs(m), L + 1):
                k, f = (l, abs(m)), 1.0 if m == 0 else np.sqrt(2.0)
                self.P[i, :, l] = f * p[k]
                self.Q[i, :, l] = f * (dd[k] - c / s * d[k] + m * m / s**2 * p[k])
                self.X[i, :, l] = f * 2 * (d[k] / s - c / s**2 * p[k])
        self.ring_weight = self.sphere.weight[::n_phi]

    def rate(self, a):
        c, c4 = (np.append(q, 0.0)[self.index][:, :, None] for q in (a, self.D4 * a))
        w, d4, re = ((m @ q)[:, :, 0].T @ self.t0 for m, q in ((self.P, c), (self.P, c4), (self.Q, c)))
        im = (self.X @ c)[:, :, 0].T @ self.t1
        f = -(w**4 * d4 - w**3 * (re**2 + im**2)) / 12
        ring = (f * self.ring_weight[:, None]) @ self.t0.T                 # (rings, m)
        out = (self.P.transpose(0, 2, 1) @ ring.T[:, :, None])[:, :, 0]      # (m, l)
        b = np.zeros(len(a) + 1)
        b[self.index] = out
        return b[:-1]

    def metric(self, t, r=RADIUS):
        """(g, dr_g, dt_g) at time t on the sphere: covariant 4-metrics (points, 4, 4), index 0 is t; dr at fixed t."""
        a = self.coefficients(t - r)
        b = self.rate(a)
        th, ph = self.sphere.theta, self.sphere.phi
        n = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], 1)
        et = np.stack([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)], 1)
        ep = np.stack([-np.sin(ph), np.cos(ph), 0 * ph], 1)

        def parts(q):
            return self.Y @ q, self.Y @ (self.lap * q), (self.Yt @ q)[:, None] * et + (self.Yp @ q)[:, None] * ep

        def build(guu, w, G, unit):
            g = np.zeros((len(w), 4, 4))
            g[:, 0, 0] = guu
            g[:, 0, 1:] = g[:, 1:, 0] = -(guu + w)[:, None] * n - G
            nn, nG = n[:, :, None] * n[:, None, :], n[:, :, None] * G[:, None, :]
            g[:, 1:, 1:] = (guu + 2 * w)[:, None, None] * nn + nG + nG.transpose(0, 2, 1) + unit * (np.eye(3) - nn)
            return g

        (w, lw, G), (wd, lwd, Gd) = parts(a), parts(b)
        g = build(-(w * w + w * lw) + 2 / (r * w) + (G * G).sum(1), w, G, 1.0)
        du = build(-(2 * w * wd + wd * lw + w * lwd) - 2 * wd / (r * w * w) + 2 * (G * Gd).sum(1), wd, Gd, 0.0)
        dr = build(-2 / (r * r * w), 0 * w, 0 * G, 0.0) - du        # t fixed: du = -dr
        return g, dr, du

    def at_infinity(self, times, l_out, u_start, shift=0.0):
        """News and strain modes (times, modes l = 2..l_out) at the inertial times, which begin with u_start + shift on the slice u_start
        (shift = the sphere's radius: both codes count time as t at the sphere)."""
        U = self.u[self.u > u_start - 0.1]
        F0 = self.integral(u_start)
        F = u_start + shift + (self.integral(U) - F0) @ self.Y.T                    # (U, points)
        c, i = self.coefficients(U), self.integral(U) - F0
        conj = lambda q: (q @ self.S_re.T) - 1j * (q @ self.S_im.T)          # ethbar^2 of a real function
        news, strain = conj(c) / (c @ self.Y.T), conj(i)
        # read at the wanted F, point by point of the sphere, by the polynomial through eight neighbouring slices
        first = np.clip((F[:, None, :] < np.asarray(times)[None, :, None]).sum(0) - 4, 0, len(U) - 8)           # (times, points)
        P = np.arange(F.shape[1])
        x = np.stack([F[first + j, P] for j in range(8)]) - np.asarray(times)[:, None]
        N, H = np.zeros(first.shape, complex), np.zeros(first.shape, complex)
        for j in range(8):
            weight = np.prod([x[k] / (x[k] - x[j]) for k in range(8) if k != j], axis=0)
            N += weight * news[first + j, P]
            H += weight * strain[first + j, P]
        B = (self.sphere.spin_minus_2(l_out).conj() * self.sphere.weight[:, None])
        return N @ B, H @ B
