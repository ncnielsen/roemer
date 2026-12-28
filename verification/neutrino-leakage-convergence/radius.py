#!/usr/bin/env python3
"""radius.py [STEP]: reference R by a second program. NR_EOS_TABLE: the table (h5py, scipy).

The star from the table's file (own integration of the TOV equations), the rates of Ruffert, Janka & Schaefer 1996 (appendices A and B)
with exact Fermi integrals, the bremsstrahlung of Burrows et al. 2006, D = 6 in the diffusion time, one nucleon's blocking as the
program's default; optical depths along the radius. Nothing is taken from the program."""
import os, sys
import numpy as np
import h5py
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline

STEP = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-3
C, GM, MSUN = 2.99792458e10, 1.32712440018e26, 1.98840987e33
LU = GM / C**2
RHO = MSUN / LU**3
MEV, HC, NA, MEC2, S0, AL, Q = 1.602176634e-6, 1.23984198e-10, 6.02214076e23, 0.51099895, 1.76e-44, 1.25, 1.2935
CA, CV, G0, AF = 0.5, 0.5 + 2 * 0.23, 5.565e-2, 1 / 137.036

# F_k(z), exact, as splines of ln F
z = np.concatenate((np.arange(-60, -5, 1.0), np.arange(-5, 40, 0.1), np.arange(40, 221, 1.0)))
exact = lambda k, z: quad(lambda x: x**k / (np.exp(np.clip(x - z, -700, 700)) + 1), 0, max(z, 0), limit=200)[0] + quad(lambda x: x**k / (np.exp(min(x - z, 700)) + 1), max(z, 0), max(z, 0) + 60, limit=200)[0]
SPL = {k: CubicSpline(z, [np.log(exact(k, v)) for v in z]) for k in (2, 3, 4, 5)}
F = lambda k, v: np.exp(SPL[k](v)) if v > -60 else np.exp(SPL[k](-60.0) + v + 60)
b = lambda x: 1 / (1 + np.exp(np.clip(x, -700, 700)))

f = h5py.File(os.environ["NR_EOS_TABLE"])
lr, lt, ye = f["logrho"][:], f["logtemp"][:], f["ye"][:]


def slice_at(key, T):
    j = min(max(int(np.searchsorted(lt, np.log10(T))) - 1, 0), len(lt) - 2)
    w = min(max((np.log10(T) - lt[j]) / (lt[j + 1] - lt[j]), 0), 1)
    return (1 - w) * f[key][:, j, :] + w * f[key][:, j + 1, :]


munu, lp, le, shift = slice_at("mu_e", 0.01) - slice_at("muhat", 0.01), slice_at("logpress", 0.01), slice_at("logenergy", 0.01), f["energy_shift"][0]
YE = []
for i in range(len(lr)):
    m = munu[:, i]
    s = np.where((m[:-1] < 0) & (m[1:] >= 0))[0]
    YE.append(ye[np.argmin(abs(m))] if len(s) == 0 else ye[s[0]] - m[s[0]] * (ye[s[0] + 1] - ye[s[0]]) / (m[s[0] + 1] - m[s[0]]))
YE = np.array(YE)
P = np.array([np.interp(YE[i], ye, lp[:, i]) for i in range(len(lr))])
E = np.array([(10 ** np.interp(YE[i], ye, le[:, i]) - shift) / C**2 for i in range(len(lr))])
keep = np.concatenate(([True], np.diff(np.maximum.accumulate(P)) > 0))
p_of = lambda x: 10 ** np.interp(x, lr, P) / (RHO * C**2)
x_of = lambda p: np.interp(np.log10(p * RHO * C**2), P[keep], lr[keep])


def rhs(r, s):
    p, m = max(s[0], 1e-60), s[1]
    x = x_of(p)
    e = 10**x / RHO * (1 + np.interp(x, lr, E))
    dnu = (m + 4 * np.pi * r**3 * p) / (r * (r - 2 * m))
    return [-(e + p) * dnu, 4 * np.pi * r * r * e, dnu, (1 / np.sqrt(1 - 2 * m / r) - 1) / r]


stop = lambda r, s: s[0] - p_of(np.log10(RHO * 1e-10))
stop.terminal = True
sol = solve_ivp(rhs, (1e-6, 30), [p_of(np.log10(8e14)), 0, 0, 0], events=stop, rtol=1e-10, atol=1e-18, max_step=0.005)
rr, mm = sol.t[-1], sol.y[1][-1]
rbar = sol.t * np.exp(sol.y[3])
rbar *= 0.5 * (rr - mm + np.sqrt(rr * (rr - 2 * mm))) / rbar[-1]
nu = sol.y[2] - sol.y[2][-1] + 0.5 * np.log(1 - 2 * mm / rr)
lrho = x_of(sol.y[0])
print(f"star: M = {mm:.5f}, isotropic radius {rbar[-1]:.5f}")

hot = {k: slice_at(k, 10.0) for k in ("mu_e", "mu_p", "mu_n", "Xn", "Xp")}


def comp(x, y):
    i = min(max(int(np.searchsorted(lr, x)) - 1, 0), len(lr) - 2)
    w = (x - lr[i]) / (lr[i + 1] - lr[i])
    return [(1 - w) * np.interp(y, ye, hot[k][:, i]) + w * np.interp(y, ye, hot[k][:, i + 1]) for k in ("mu_e", "mu_p", "mu_n", "Xn", "Xp")]


def rates(x, y, c, tau, T=10.0):
    """kappa (1/cm; three species' number, then energy) and a function for the effective rates."""
    rho = 10**x
    me, mp, mn, xn, xp = c
    he, hn, hp = me / T, mn / T, (mp + Q) / T
    eq = he - (mn - mp) / T
    h = [eq * -np.expm1(-tau[0]), -eq * -np.expm1(-tau[1]), 0.0]
    ynp, ypn = 1 - y, y
    d = np.expm1(hp - hn)
    if y < 0.5 and d != 0 and 0 <= (2 * y - 1) / d <= 1 - y:
        ynp = (2 * y - 1) / d
    if y > 0.5 and d != 0 and 0 <= np.exp(hp - hn) * (2 * y - 1) / d <= y:
        ypn = np.exp(hp - hn) * (2 * y - 1) / d
    kk = S0 * NA * rho * (T / MEC2) ** 2
    ks = kk * ((1 + 5 * AL**2) / 24 * (1 - y) / (1 + 2 / 3 * max(hn, 0)) + (4 * (CV - 1) ** 2 + 5 * AL**2) / 24 * y / (1 + 2 / 3 * max(hp, 0)))
    ka = [kk * (1 + 3 * AL**2) / 4 * ynp * b(he - F(5, h[0]) / F(4, h[0])), kk * (1 + 3 * AL**2) / 4 * ypn * b(-he - F(5, h[1]) / F(4, h[1])), 0.0]
    kap = np.array([(ks + ka[s]) * F(4 + j, h[s]) / F(2 + j, h[s]) for j in (0, 1) for s in range(3)])

    def effective():
        beta, h3 = S0 * C / MEC2**2, HC**3
        rb = [(1 + 3 * AL**2) / 8 * beta * NA * rho * yy * 8 * np.pi / h3 * T**5 * F(4, s * he) * b(n - F(5, s * he) / F(4, s * he)) for yy, s, n in ((ypn, 1, h[0]), (ynp, -1, h[1]))]
        qb = [rb[0] * T * F(5, he) / F(4, he), rb[1] * T * F(5, -he) / F(4, -he)]
        ee = (8 * np.pi / h3 * T**4) ** 2 * F(3, he) * F(3, -he)
        xx = 0.5 * (F(4, he) / F(3, he) + F(4, -he) / F(3, -he))
        re = ((CV - CA) ** 2 + (CV + CA) ** 2) / 36 * beta * ee * b(h[0] - xx) * b(h[1] - xx)
        rx = ((CV - CA) ** 2 + (CV + CA - 2) ** 2) / 36 * beta * ee * b(-xx) ** 2
        g = G0 * np.sqrt((np.pi**2 + 3 * he**2) / 3)
        s = 1 + 0.5 * g * g / (1 + g)
        base = np.pi**3 / (3 * AF) * beta * T**8 / h3**2 * g**6 * np.exp(-g) * (1 + g)
        ge, gx = CV**2 * base * b(h[0] - s) * b(h[1] - s), (CV - 1) ** 2 * base * b(-s) ** 2
        fq = T * s
        br = 2.9988e7 * 0.5 * T**4.5 * rho**2 * (xn**2 + xp**2 + 28 / 3 * xn * xp)
        qbr = 6.5428 / 2.9988 * T * br
        R = [rb[0] + re + ge + br, rb[1] + re + ge + br, rx + gx + br]
        Qe = [qb[0] + re * T * xx + ge * fq + qbr, qb[1] + re * T * xx + ge * fq + qbr, rx * T * xx + gx * fq + qbr]
        out = []
        for j, rate in ((0, R), (1, Qe)):
            for s in range(3):
                n = 4 * np.pi / h3 * T ** (3 + j) * F(2 + j, h[s])
                tau_, k_ = tau[3 * j + s], kap[3 * j + s]
                out.append(rate[s] / (1 + 6 * tau_**2 / (C * k_) * rate[s] / n))
        return np.array(out)

    return kap, effective


def solve(step, show=False):
    rs = np.interp(-10.0, -lrho, rbar)  # rho = 1e10 g/cm^3; the cold matter outside neither absorbs nor emits
    r = np.linspace(rs, 0, int(np.ceil(rs / step)) + 1)
    lx, al, areal = np.interp(r, rbar, lrho), np.exp(np.interp(r, rbar, nu)), np.interp(r, rbar, sol.t)
    psi2 = np.where(r > 1e-3, areal / np.maximum(r, 1e-3), areal[-2] / r[-2])
    tau, L, far, last = np.zeros(6), np.zeros(6), np.zeros(6), None
    d = r[0] - r[1]
    told = [np.argmin(abs(r - v)) for v in (6.0, 6.4, 6.5, 6.55, 6.6, 6.65, 6.7, 6.75, 6.8)] if show else []
    proper = np.concatenate(([0], np.cumsum(0.5 * d * (psi2[1:] + psi2[:-1]))))
    edge = (rbar[-1] - r[0]) * psi2[0]
    if show:
        print("r; depth, tau/kappa and the length to the star's surface (energy; nu_e, anti-nu_e, nu_x; proper lengths)")
    for i in range(len(r)):
        y = np.interp(lx[i], lr, YE)
        c = comp(lx[i], y)
        if last is not None:
            t = tau.copy()
            for _ in range(100):
                new = tau + 0.5 * d * (last + rates(lx[i], y, c, t)[0] * LU * psi2[i])
                done = np.all(abs(new - t) <= 1e-12 * new)
                t = new
                if done:
                    break
            tau = t
        k, eff = rates(lx[i], y, c, tau)
        last = k * LU * psi2[i]
        if i in told:
            print(f"  {r[i]:.2f}  depth {tau[3:].round(3)}  tau/kappa {(tau[3:] / (k[3:] * LU)).round(4)}  length {proper[i] + edge:.4f}")
        dL = (0.5 if i in (0, len(r) - 1) else 1.0) * d * 4 * np.pi * r[i] ** 2 * al[i] * psi2[i] ** 3 * LU**3 * eff()
        L, far = L + dL, far + al[i] * dL
    n, e = L[:3] * [1, 1, 4], L[3:] * [1, 1, 4]
    print(f"step {d:.2e}, surface {rs:.5f}: L = {e[0] * MEV:.5e} {e[1] * MEV:.5e} {e[2] * MEV:.5e} erg/s; N = {n[0]:.5e} {n[1]:.5e} {n[2]:.5e} 1/s; mean {e[0] / n[0]:.3f} {e[1] / n[1]:.3f} {e[2] / n[2]:.3f} MeV; depth at the centre {tau[:3].round(1)}")

    far = far[3:] * [1, 1, 4] * MEV
    print(f"  with the energy's redshift to infinity (one more lapse): L = {far[0]:.5e} {far[1]:.5e} {far[2]:.5e} erg/s")


solve(2 * STEP)
solve(STEP, True)
