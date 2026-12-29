#!/usr/bin/env python3
"""stars.py: the stars of this study, on a grid of radii, with the leakage's rates and opacities along the radius.

Run alone it prints the stars' masses and radii and nothing about neutrinos. NR_EOS_TABLE and NR_EOS_TABLE_2: LS220 and APR.
The rates are those of ../neutrino-leakage-convergence/radius.py (Ruffert, Janka & Schaefer 1996, appendices A and B, exact Fermi
integrals, bremsstrahlung of Burrows et al. 2006, one nucleon's blocking), here for any temperature profile and split into the parts
that a transport calculation needs."""
import os
from types import SimpleNamespace
import numpy as np
import h5py
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline

C, GM, MSUN = 2.99792458e10, 1.32712440018e26, 1.98840987e33
LU = GM / C**2
RHO = MSUN / LU**3
MEV, HC, NA, MEC2, S0, AL, Q = 1.602176634e-6, 1.23984198e-10, 6.02214076e23, 0.51099895, 1.76e-44, 1.25, 1.2935
CA, CV, G0, AF = 0.5, 0.5 + 2 * 0.23, 5.565e-2, 1 / 137.036
ABS, SCA = (1 + 3 * AL**2) / 4, S0 * NA / MEC2**2
EDGE = RHO * 1e-10  # the star ends here, g/cm^3
CUT = 1e10  # cold stars: heated above this density, neither absorbing nor emitting below it

z = np.concatenate((np.arange(-60, -5, 1.0), np.arange(-5, 40, 0.1), np.arange(40, 221, 1.0)))
exact = lambda k, z: quad(lambda x: x**k / (np.exp(np.clip(x - z, -700, 700)) + 1), 0, max(z, 0), limit=200)[0] + quad(lambda x: x**k / (np.exp(min(x - z, 700)) + 1), max(z, 0), max(z, 0) + 60, limit=200)[0]
SPL = {k: CubicSpline(z, [np.log(exact(k, v)) for v in z]) for k in (2, 3, 4, 5)}
F = lambda k, v: np.exp(SPL[k](v)) if v > -60 else np.exp(SPL[k](-60.0) + v + 60)
b = lambda x: 1 / (1 + np.exp(np.clip(x, -700, 700)))


class Table:
    KEYS = ("mu_e", "mu_p", "mu_n", "Xn", "Xp", "logpress", "logenergy")

    def __init__(self, path):
        with h5py.File(path) as f:
            self.lr, self.lt, self.ye, self.shift = f["logrho"][:], f["logtemp"][:], f["ye"][:], f["energy_shift"][0]
            self.d = {k: f[k][:] for k in self.KEYS}
        munu = self.at_t("mu_e", 0.01) - self.at_t("mu_n", 0.01) + self.at_t("mu_p", 0.01)
        out = []
        for i in range(len(self.lr)):
            m = munu[:, i]
            s = np.where((m[:-1] < 0) & (m[1:] >= 0))[0]
            out.append(self.ye[np.argmin(abs(m))] if len(s) == 0 else self.ye[s[0]] - m[s[0]] * (self.ye[s[0] + 1] - self.ye[s[0]]) / (m[s[0] + 1] - m[s[0]]))
        self.cold_ye = np.array(out)

    def at_t(self, key, T):
        j = min(max(int(np.searchsorted(self.lt, np.log10(T))) - 1, 0), len(self.lt) - 2)
        w = min(max((np.log10(T) - self.lt[j]) / (self.lt[j + 1] - self.lt[j]), 0), 1)
        return (1 - w) * self.d[key][:, j, :] + w * self.d[key][:, j + 1, :]

    def at(self, keys, x, T, y):
        """Linear in log rho, log T and Y_e, as the program."""
        def place(g, v):
            i = min(max(int(np.searchsorted(g, v)) - 1, 0), len(g) - 2)
            return i, min(max((v - g[i]) / (g[i + 1] - g[i]), 0), 1)
        (i, u), (j, v), (k, w) = place(self.lr, x), place(self.lt, np.log10(T)), place(self.ye, y)
        W = np.array([1 - w, w])[:, None, None] * np.array([1 - v, v])[None, :, None] * np.array([1 - u, u])[None, None, :]
        return [float((W * self.d[q][k:k + 2, j:j + 2, i:i + 2]).sum()) for q in keys]

    def ye_of(self, x):
        return float(np.interp(x, self.lr, self.cold_ye))


def uniform(T):
    return lambda x, xc: T


# name: table (1 LS220, 2 APR), central density, T(log10 rho, log10 central rho) in MeV, heated before the structure is solved?
STARS = {
    "1 LS220, 10 MeV (known)": (1, 8e14, uniform(10.0), False),
    "2 LS220, 5 MeV": (1, 8e14, uniform(5.0), False),
    "3 LS220, 20 MeV": (1, 8e14, uniform(20.0), False),
    "4 LS220, hot middle": (1, 8e14, lambda x, xc: 2 + 28 * 10 ** ((x - xc) / 3), False),
    "5 LS220, hot shell": (1, 8e14, lambda x, xc: 5 + 20 * np.exp(-((x - 14) ** 2) / 0.5), False),
    "6 LS220, light, 10 MeV": (1, 4e14, uniform(10.0), False),
    "7 LS220, hot envelope": (1, 8e14, lambda x, xc: 20 * 10 ** (0.3 * min(x - 14, 0)), True),
    "8 APR, 10 MeV": (2, 8e14, uniform(10.0), False),
    "9 APR, hot envelope": (2, 1e15, lambda x, xc: 20 * 10 ** (0.3 * min(x - 14, 0)), True),
}
_tables = {}


def table(n):
    if n not in _tables:
        _tables[n] = Table(os.environ["NR_EOS_TABLE" if n == 1 else "NR_EOS_TABLE_2"])
    return _tables[n]


def structure(name):
    """The TOV star: functions of the isotropic radius r, G = c = M_sun = 1."""
    n, rhoc, temp, heated = STARS[name]
    t, xc = table(n), np.log10(rhoc)
    if heated:
        x = np.linspace(6.5, xc + 0.1, 3000)
        T = [temp(v, xc) for v in x]
        P, E = np.array([t.at(("logpress", "logenergy"), v, u, t.ye_of(v)) for v, u in zip(x, T)]).T
    else:
        x, p, e = t.lr, t.at_t("logpress", 0.01), t.at_t("logenergy", 0.01)
        P = np.array([np.interp(t.cold_ye[i], t.ye, p[:, i]) for i in range(len(x))])
        E = np.array([np.interp(t.cold_ye[i], t.ye, e[:, i]) for i in range(len(x))])
    E = (10**E - t.shift) / C**2
    keep = np.concatenate(([True], np.diff(np.maximum.accumulate(P)) > 0))
    p_of = lambda v: 10 ** np.interp(v, x, P) / (RHO * C**2)
    x_of = lambda p: np.interp(np.log10(p * RHO * C**2), P[keep], x[keep])

    def rhs(r, s):
        p, m = max(s[0], 1e-60), s[1]
        v = x_of(p)
        e = 10**v / RHO * (1 + np.interp(v, x, E))
        dnu = (m + 4 * np.pi * r**3 * p) / (r * (r - 2 * m))
        return [-(e + p) * dnu, 4 * np.pi * r * r * e, dnu, (1 / np.sqrt(1 - 2 * m / r) - 1) / r]

    stop = lambda r, s: s[0] - p_of(np.log10(EDGE))
    stop.terminal = True
    sol = solve_ivp(rhs, (1e-6, 200), [p_of(xc), 0, 0, 0], events=stop, rtol=1e-10, atol=1e-18, max_step=0.005)
    rr, mm = sol.t[-1], sol.y[1][-1]
    rbar = sol.t * np.exp(sol.y[3])
    rbar *= 0.5 * (rr - mm + np.sqrt(rr * (rr - 2 * mm))) / rbar[-1]
    nu = sol.y[2] - sol.y[2][-1] + 0.5 * np.log(1 - 2 * mm / rr)
    x = x_of(sol.y[0])
    return SimpleNamespace(name=name, t=t, xc=xc, temp=temp, heated=heated, M=mm, R=rr, r=rbar, areal=sol.t, m=sol.y[1], nu=nu, x=x,
                           hot_edge=rbar[-1] if heated else float(np.interp(-np.log10(CUT), -x, rbar)))


def rates(t, x, y, T, tau):
    """At one state: opacities 1/cm, free rates 1/(cm^3 s) and MeV/(cm^3 s), densities 1/cm^3 and MeV/cm^3. [number, energy] x species."""
    rho = 10**x
    me, mp, mn, xn, xp = t.at(("mu_e", "mu_p", "mu_n", "Xn", "Xp"), x, T, y)
    he, hn, hp = me / T, mn / T, (mp + Q) / T
    eq = he - (mn - mp) / T
    h = [eq * -np.expm1(-tau[0]), -eq * -np.expm1(-tau[1]), 0.0]
    ynp, ypn = 1 - y, y
    d = np.expm1(hp - hn)
    if y < 0.5 and d != 0 and 0 <= (2 * y - 1) / d <= 1 - y:
        ynp = (2 * y - 1) / d
    if y > 0.5 and d != 0 and 0 <= np.exp(hp - hn) * (2 * y - 1) / d <= y:
        ypn = np.exp(hp - hn) * (2 * y - 1) / d
    kk = SCA * rho * T**2
    ks = kk * ((1 + 5 * AL**2) / 24 * (1 - y) / (1 + 2 / 3 * max(hn, 0)) + (4 * (CV - 1) ** 2 + 5 * AL**2) / 24 * y / (1 + 2 / 3 * max(hp, 0)))
    ka = np.array([kk * ABS * ynp * b(he - F(5, h[0]) / F(4, h[0])), kk * ABS * ypn * b(-he - F(5, h[1]) / F(4, h[1])), 0.0])
    spec = np.array([[F(4 + j, h[s]) / F(2 + j, h[s]) for s in range(3)] for j in (0, 1)])
    beta, h3 = S0 * C / MEC2**2, HC**3
    rb = np.array([(1 + 3 * AL**2) / 8 * beta * NA * rho * yy * 8 * np.pi / h3 * T**5 * F(4, s * he) * b(n - F(5, s * he) / F(4, s * he)) for yy, s, n in ((ypn, 1, h[0]), (ynp, -1, h[1]))] + [0.0])
    qb = rb * T * np.array([F(5, he) / F(4, he), F(5, -he) / F(4, -he), 0])
    ee = (8 * np.pi / h3 * T**4) ** 2 * F(3, he) * F(3, -he)
    xx = 0.5 * (F(4, he) / F(3, he) + F(4, -he) / F(3, -he))
    re = ((CV - CA) ** 2 + (CV + CA) ** 2) / 36 * beta * ee * b(h[0] - xx) * b(h[1] - xx)
    rx = ((CV - CA) ** 2 + (CV + CA - 2) ** 2) / 36 * beta * ee * b(-xx) ** 2
    g = G0 * np.sqrt((np.pi**2 + 3 * he**2) / 3)
    s = 1 + 0.5 * g * g / (1 + g)
    base = np.pi**3 / (3 * AF) * beta * T**8 / h3**2 * g**6 * np.exp(-g) * (1 + g)
    ge, gx = CV**2 * base * b(h[0] - s) * b(h[1] - s), (CV - 1) ** 2 * base * b(-s) ** 2
    br = 2.9988e7 * 0.5 * T**4.5 * rho**2 * (xn**2 + xp**2 + 28 / 3 * xn * xp)
    rp = np.array([re + ge + br, re + ge + br, rx + gx + br])
    qp = np.array([re, re, rx]) * T * xx + np.array([ge, ge, gx]) * T * s + 6.5428 / 2.9988 * T * br
    dens = np.array([[4 * np.pi / h3 * T ** (3 + j) * F(2 + j, h[s]) for s in range(3)] for j in (0, 1)])
    return SimpleNamespace(ks=ks * spec, ka=ka * spec, k=(ks + ka) * spec, beta=np.array([rb, qb]), pair=np.array([rp, qp]), dens=dens, h=np.array(h),
                           sca2=ks / T**2, abs2=kk * ABS * np.array([ynp, ypn, 0.0]) / T**2, he=he)


def grid(star, eps):
    """Radii from the hot edge inwards: density and temperature change by less than a factor e^eps from one to the next, r by eps."""
    r = np.linspace(star.hot_edge, 1e-4, 400001)
    x = np.interp(r, star.r, star.x)
    T = np.array([star.temp(v, star.xc) for v in np.linspace(6, 16, 20001)])
    lT = np.interp(x, np.linspace(6, 16, 20001), np.log(T))
    w = np.maximum(np.maximum(abs(np.gradient(x, r)) * np.log(10), abs(np.gradient(lT, r)) * 2), 1.0)
    s = np.concatenate(([0], np.cumsum(0.5 * (w[1:] + w[:-1]) * -np.diff(r))))
    return np.interp(np.linspace(0, s[-1], int(np.ceil(s[-1] / eps)) + 1), s, r)


def profile(name, eps, star=None, cells=None):
    """Everything on the nodes, from the hot edge inwards; depths by the trapezoidal rule, kappa(tau) solved at each node.
    cells=h: instead the centres of cells of size h along the radius, one state per cell, as a grid sees the star."""
    s = star or structure(name)
    r = grid(s, eps) if cells is None else (np.arange(int(np.ceil(s.r[-1] / cells)))[::-1] + 0.5) * cells
    if cells is not None:
        r = r[r < s.hot_edge]
    at = lambda v: np.interp(r, s.r, v)
    x, al, areal = at(s.x), np.exp(at(s.nu)), at(s.areal)
    psi2 = areal / r
    prop = np.concatenate(([0], np.cumsum(0.5 * (r[:-1] - r[1:]) * (psi2[1:] + psi2[:-1]))))  # proper depth below the hot edge
    out = [s.r > r[0]]
    ro = np.concatenate(([r[0]], s.r[out[0]]))
    po = np.concatenate(([psi2[0]], (s.areal / s.r)[out[0]]))
    beyond = float(np.sum(0.5 * np.diff(ro) * (po[1:] + po[:-1])))  # from the first node to the star's surface
    T = np.array([s.temp(v, s.xc) for v in x])
    y = np.array([s.t.ye_of(v) for v in x])
    tau, last, got, taus = np.zeros((2, 3)), None, [], []
    for i in range(len(r)):
        if last is not None:
            d = 0.5 * (prop[i] - prop[i - 1]) * LU
            new = tau
            for _ in range(100):
                q = rates(s.t, x[i], y[i], T[i], new[0])
                nxt = tau + d * (last + q.k)
                done = np.all(abs(nxt - new) <= 1e-11 * nxt)
                new = nxt
                if done:
                    break
            tau = new
        elif cells is not None:  # half a cell from the cell's centre to its outer neighbour's half, which is transparent
            tau = tau + 0.5 * cells * psi2[0] * LU * rates(s.t, x[0], y[0], T[0], tau[0]).k
        q = rates(s.t, x[i], y[i], T[i], tau[0])
        last = q.k
        got.append(q)
        taus.append(tau)
    p = SimpleNamespace(**{k: np.array([getattr(q, k) for q in got]) for k in vars(got[0])})
    p.star, p.r, p.x, p.T, p.y, p.al, p.areal, p.psi2, p.prop, p.beyond, p.tau = s, r, x, T, y, al, areal, psi2, prop, beyond, np.array(taus)
    p.free = p.beta + p.pair
    return p


if __name__ == "__main__":
    print("name | M | areal radius | isotropic radius | hot edge | 2M/R largest | T at centre, 1e14, 1e12, 1e11, 1e10")
    for n in STARS:
        s = structure(n)
        T = [s.temp(v, s.xc) for v in (s.xc, 14, 12, 11, 10)]
        q = np.diff(np.log(s.areal[5:]) - s.nu[5:])
        print(f"{n} | {s.M:.4f} | {s.R:.4f} | {s.r[-1]:.4f} | {s.hot_edge:.4f} | {np.max(2 * s.m / s.areal):.3f} | {np.round(T, 2)} | radius over lapse grows outwards: {bool(np.all(q > 0))}, r at 1e14, 1e12, 1e11, 1e10 {np.interp([-14, -12, -11, -10], -s.x, s.r).round(3)}")
    for n in (1, 2):
        t = table(n)
        m = t.at(("mu_n", "mu_p", "Xn", "Xp"), 7.0, 1.0, 0.3)
        print(f"table {n}: mu_n - mu_p - T ln(Xn/Xp) = {m[0] - m[1] - np.log(m[2] / m[3]):.4f} MeV in thin hot matter; lowest Y_e {t.ye[0]}")
